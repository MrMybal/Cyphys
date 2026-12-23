# Solver Design — TGS Soft & XPBD

## TGS Soft (Temporal Gauss-Seidel with Substepping & Soft Constraints)

Inspired by Erin Catto / Box2D v3, `TgsSoftSolver` divides each frame `dt` into `substeps` (`h = dt / substeps`, default `4`).

### Per step (once)

1. **Warm-start lookup** (parallel, read-only): every contact point looks up its cached impulse in a flat open-addressing
   table keyed by `(bodyA, bodyB, featureId)`. Impulses are stored per substep together with the `h` they were computed
   with and are rescaled by `h_new / h_old`, so variable `dt` and substep counts do not over- or under-shoot. The slot
   found is remembered so the write-back does not hash again.
2. **Gather** (per island, parallel across islands): each island owns a disjoint range of two shared arrays with
   the same indices. A `SolverBody` is what every constraint sweep reads and writes, on one 64-byte cache line: `v`,
   `w`, `invMass`, the damping factors and the frozen world inverse inertia `invI` on six numbers (`SymMat3`: the
   diagonal and the terms above it; `R I R^T` computed in f32 is symmetric to rounding only, the terms under the
   diagonal are dropped). A `SolverBodyMotion`, 64 bytes too, is what only the integrations and the position updates
   touch: COM displacement `dp`, rotation vector `dtheta`, rotation delta `dq`, per-substep velocity increments from
   gravity and forces. Scratch ownership never depends on `IJobSystem` worker indices.
3. **Contact preparation**: lever arms relative to the centers of mass (`r = q·(localPoint − localCom)`), normal/tangent
   effective masses with the frozen inertia, adjusted separation `s0 − n·(rB − rA)`, pre-solve normal relative velocity
   (`ContactPoint::relativeVelocity`).

### Per substep

1. **Velocity integration**: `v = (v + dv)·linDamp`, `w = (w + dw)·angDamp` (gravity and forces act at the COM).
2. **Warm start** joints then contacts with the accumulated impulses.
3. **Velocity iterations** (`useBias = true`), joints then contacts. With frequency `f` (`contactHertz`, clamped to
   `0.25 / h`) and damping ratio `zeta`: `omega = 2 pi f`, `a1 = 2 zeta + h omega`, `a2 = h omega a1`, `a3 = 1 / (1 + a2)`,
   `biasRate = omega / a1`, `massScale = a2 a3`, `impulseScale = a3`.
   - Speculative points (`s > 0`): `bias = s / h` (always, also during relaxation) — the gap may close within the
     substep, nothing more.
   - Penetrating points: `bias = max(biasRate · min(s + allowedPenetration, 0), −maxPushOutVelocity)`, soft mass/impulse
     scaling.
   - 2D Coulomb friction is always clamped to `mu · jN` (it vanishes with the normal impulse).
   - The current separation is `s0' + n·(dpB − dpA + dqB·rB − dqA·rA)`, refreshed once per substep phase (positions are
     constant during the iterations).
4. **Position integration**: `dp += v h`, `dq = exp(w h)·dq`.
5. **Relaxation iterations** (`useBias = false`).
6. `totalNormalImpulse += normalImpulse` (impulse delivered during the substep).

### After the substeps

1. **Restitution pass** (Box2D v3): only points with `relativeVelocity < −threshold` that actually received an impulse
   (`maxNormalImpulse > 0`) get `impulse = −m (vn + e · relativeVelocity)`, clamped on the accumulated impulse.
   Speculative points that never touched do not bounce.
2. **Scatter**: `origin += R0·c + dp − R1·c` (bodies rotate about their center of mass), velocities, rotation, world
   inertia (updated once per step).
3. Impulses, `relativeVelocity`, `maxNormalImpulse` and `totalNormalImpulse` are written back to the manifolds (contact
   events) and to the warm-start cache. The cache keeps the impulses per body pair: pairs sorted by `(bodyA, bodyB)`,
   the points of a pair sorted by feature id. Before the solve, one merge of the manifold list (sorted the same way by
   the broad phase) with the cache gives every point its cached impulses and its place in the cache of the step; the
   merge runs in parallel on chunks that start on a pair boundary. After the solve every point writes its own place
   (when several points share a key, the last one in manifold order). Points that no manifold wrote for more than 4
   steps leave the cache every 32 steps. A manifold list that is not sorted by pair is merged through a sorted index.
4. Sleep: islands touching or jointed to a moving kinematic body never sleep.

## Kinematic Bodies

A kinematic body moves with the dynamic ones: the contacts and the joints start from its pose at the beginning of the
step, its proxies advance by `v h` and `w h` at every substep (`moveProxy`, and `JointManager::moveJointProxy` for its
anchors), and `PhysicsWorld::moveKinematics` puts the body itself at its new pose after the solve. Moved before the
narrow phase, its motion would count twice, in the separations and in its speed: what it carries would float ahead of
it. Only the islands flagged `touchesMovingKinematic` have proxies to advance.

A contact found at the beginning of the step sees `speculativeDistance` ahead. When a kinematic body goes further than
that in the step and the pair does not touch yet, the narrow phase looks at the pair again where the body arrives
(`PhysicsWorld::collideOnArrival`), with the bounds of both poses in the pair tree (nothing to do while its fat bounds
surely hold them: `PhysicsWorld::hasRoomAhead`). Every point gets back the gap there
is at the beginning, which the proxy closes during the substeps: the body it hits leaves when it is reached, not a step
later. A point without such a gap is dropped: the body came from another side, or went past the middle of the other.

## Joint Integration

`JointManager` plugs into `TgsSoftSolver` via `SubstepConstraintHooks` (`prepare`, `warmStart`, `solveVelocity`,
`positionsUpdated`, `finalize`) and works directly on the island `SolverBody` and `SolverBodyMotion` arrays
(kinematic/static sides use a per-joint proxy body and motion). Each joint keeps a compact cache: lever arms and frames at the beginning of the step, then once per
substep phase the current anchors (`r = dq·r0`), anchor separation, frame axes, relative angles, point-block `K⁻¹` and
row Jacobians/masses — nothing is recomputed per iteration. That data depends on the poses only, and the poses change
only in the position integration: `positionsUpdated` computes it, and the `warmStart` of the next substep reuses it
(the first substep computes it in `warmStart`). The cache keeps what every stage reads of every joint type in its
first four cache lines; rows and proxies come after.

Each island hook has a subset version (`prepareSubset`, `warmStartSubset`, `solveVelocitySubset`,
`positionsUpdatedSubset`, `finalizeSubset`) that runs only the listed constraint indices. A joint writes only its own
cache, its proxies and its two bodies, so the large-island solver runs the joints of one colour concurrently. A client
that leaves the subset hooks empty is still run through the island hooks, one stage each.

- **Soft joints**: `JointDesc::stiffnessHertz` / `dampingRatio` drive the same soft step as contacts (clamped to
  `0.25 / h`; `stiffnessHertz <= 0` selects that maximum).
- **Warm starting**: all accumulators persist across substeps and steps (rescaled when `h` changes).
- **Rows**: ball-socket 3×3 block, Fixed/Slider 3×3 angular block, Hinge 2×2 angular block, generic 1D rows. Linear rows
  use the exact prismatic Jacobian `((rA + d) × n)` on body A. Limits are speculative inequality rows (lower/upper
  accumulators). A limit of angle acts about the axis its angle turns about, which is an axis of A for a hinge only:
  halfway between the axes of A and B for the twist of a ConeTwist, the gradient of the ellipse for its cone, the
  gradient of the rotation vector for a SixDof with two or three turning axes. Any other axis gives energy to what leans
  on the limit. Motors are clamped per substep to `maxMotorForceOrTorque · h` with per-axis accumulators. The ConeTwist
  drive is an implicit spring-damper (`gamma = 1 / (h (c + h k))`) clamped to `maxDriveTorque · h` per axis.
- **Friction**: with `frictionTorque`, a Hinge without its motor has one toward no speed, and a ConeTwist without its
  drive has one toward no speed and no pose, both clamped to `frictionTorque · h`.
- `breakForce` / `breakTorque` are compared once per step with the largest per-substep constraint force / torque
  (`accumulated impulse / h` after the biased iterations), which is also what `lastLinearForce` / `lastAngularTorque`
  report.
- `collideConnected == false` adds a collision exclusion for the joint lifetime; `destroyJoint` removes it and wakes
  both bodies.

## Islands

`IslandBuilder` stamps union-find nodes with an epoch (no per-frame O(slots) reset). Only awake dynamic bodies and bodies
referenced by a contact or joint this step get an island. Contacts and joints to a moving kinematic body wake the island
and flag it `touchesMovingKinematic` (no sleep).

## Sleeping bodies

In a world mostly asleep, a step does not go through every body slot. `PhysicsWorld::step` first lists the bodies that
can move (`BodyStorage::collectMoving`: the kinematic bodies and the awake dynamic ones, in slot order, found by one
vectorised pass over three byte arrays). When at most one body in four can move, its per-body loops go through that
list, made again after the solve: the CCD, the motion of kinematic bodies, the body records of the narrow phase, the
islands and the sync of the trees. They visit the same bodies in the same order as a loop over every slot, so the
results are the same. Two details keep it exact: a sleeping body woken by a CCD impact is visited by the CCD in its
turn, and the islands merge, in slot order, the moving bodies with the sleeping ones a contact or a joint refers to
(with many of those, a world of sleeping jointed bodies for instance, every slot is visited, which is then cheaper than
sorting them). The snapshot is updated for the bodies that changed only (`docs/ConsumerHandoff.md`). What a sleeping
body still costs is the scans, about 0.2 ns per step.

When more than one body in four can move, the loops go through every slot as they always did: the lists would save
little, and filling them on the stepping thread takes from the workers the cache lines they have just written.

Islands of at least `SolverSettings::parallelIslandMinConstraints` constraints (contact manifolds plus joints, 128 by
default, 0 = never) are
solved by `src/dynamics/SolverLargeIsland.cpp` (Box2D v3's graph colouring and wide solver):

- **Colouring**: a serial greedy pass gives each constraint the lowest of 32 colours not used by its dynamic bodies
  (static and kinematic sides are proxies and take no colour): first the joints in island order, then the contacts,
  sharing the same body colour masks. Constraints left without a colour are solved one by one ("overflow", joints then
  contacts). A colour stage holds the colour's contact batches and its joints (blocks of 16), which touch disjoint
  bodies. Prepare, separation update and write-back run the joints' prepare, refresh and finalize in the same stages as
  the contacts. Joints keep their order relative to one another inside a colour; the joint and contact order changes, so
  results differ from the sequential solve.
- **Wide contacts**: inside a colour, contacts are grouped by point count and packed four by four (SoA): a 256-byte
  header per batch (bodies, normal, tangents, material) and 256 bytes per point of the batch (the two lever arms,
  separation, effective masses, impulses). The angular terms `r × u` and `invI (r × u)` are computed in the kernels,
  in the order the scalar solve computes them, so the normal velocity is `n·(vB − vA) + wB·(rB × n) − wA·(rA × n)`
  and the separation update `n·(dpB − dpA) + θB·(rB × n) − θA·(rA × n)`. A coloured contact never goes through the
  scalar `ContactConstraint`: prepare writes a compact record per contact in constraint order (bodies, anchors,
  warm impulses), pack fills the batches and computes the effective masses four at a time. Restitution and the
  write-back are wide; only the overflow colour uses the scalar code.
- **Stages**: gather, prepare, pack, then per substep integrate velocities, warm start, the velocity iterations colour
  by colour, integrate positions, relaxation colour by colour; then restitution, write-back, scatter, sleep. The
  separation update rides on the first relaxation sweep and the impulse totals on the last sweep of the substep (they
  are stages of their own only when there is no such sweep). Every task walks the whole stage list, claims blocks of the current stage with an atomic counter and
  waits for the blocks the others claimed; a task that has not started claimed nothing, so one task can finish alone.
- **Scheduling**: an island holding more than a worker's share of the step's constraints is solved after the other islands
  with every worker; smaller coloured islands are solved on one thread inside the island `parallelFor`. Either way the
  result is the same.

## CCD

`CcdSystem` sweeps fast CCD bodies linearly. Hits at fraction 0 (already overlapping, e.g. rolling on the ground) are
left to the discrete solver and replaced by a center ray against obstacles ahead; triggers, non-blocking responses and
excluded pairs are ignored; a TOI is enforced only when the discrete step would penetrate deeper than half the inner
extent. After an impact the remaining motion is swept again (`maxToiIterations`).

## LocalPhysicsGrid

Inside a rotating / accelerating grid every awake dynamic body receives
`−m [a_grid + ω × (ω × r) + 2 ω × v + α × r]` (grid axes, `r` from the grid pivot), scaled by `inertialTransferFactor`.

## XPBD Soft Bodies & Deformables

`XpbdSoftBody` runs `substeps` of Extended Position-Based Dynamics supporting:
- **2D Cloth & 1D Ropes** (`buildClothGrid`, `buildRope`).
- **3D Volumetric Tetrahedral Soft Bodies** (`buildTetrahedralBox`, `addTetrahedronConstraint`) with exact signed-volume gradients (`volumePressureScale` for incompressible jelly/rubber or inflated bodies).
- **Plastic Deformation** (`plasticYieldStrain`, `plasticCreepRate`, `maxPlasticStrain`) for permanent denting/crumpling.
- **Rigid-Body & Skeletal Bone Attachments** (`attachParticleToBody`) for capes, ropes, and soft appendages.
- **Full bidirectional contacts + surface friction** against every shape, chosen and filtered as for the contacts between bodies (`XpbdSettings::filter`), plus zero-allocation surface BVH refit (`refitSurfaceMesh`).
