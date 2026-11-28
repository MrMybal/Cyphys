# Solver Design — TGS Soft & XPBD

## TGS Soft (Temporal Gauss-Seidel with Substepping & Soft Constraints)

Inspired by Erin Catto / Box2D v3, `TgsSoftSolver` divides each frame `dt` into `substeps` (`h = dt / substeps`, default `4`):

1. **Velocity integration**: gravity, external forces/torques, and implicit linear/angular damping.
2. **Per-substep warm-starting**: reapplies the converged impulse from the previous substep/frame.
3. **Soft contact constraints**:
   - Given frequency `f` (`contactHertz`, default `30 Hz`) and damping ratio `zeta` (`contactDampingRatio`, default `1.0`):
     - `omega = 2 * pi * f`
     - `a1 = 2 * zeta + h * omega`
     - `a2 = h * omega * a1`
     - `a3 = 1 / (1 + a2)`
     - `biasRate = omega / a1`, `massScale = a2 * a3`, `impulseScale = a3`
   - Penetrating contacts (`liveSep <= 0`) apply critically damped push-out `bias = min(-biasRate * liveSep, maxPushOutVelocity)`.
   - Speculative contacts (`liveSep > 0`) apply `bias = -liveSep / h` to prevent fast-object penetration.
   - 2D isotropic Coulomb friction clamps `(t1, t2)` impulses to `|jT| <= mu * jN`.
4. **Position & orientation integration**: advances `WorldPos` in `double` and integrates `Quat` via exponential map, updating world inverse inertia.
5. **Relaxation iterations**: runs `relaxationIterations` with zero position bias to remove residual bounce/jitter on tall stacks (verified on 20-box towers and 1:100 mass ratios).

## Joint Integration

`JointManager` plugs directly into `TgsSoftSolver` via `SubstepConstraintHooks`, solving `Fixed`, `Point`, `Distance`, `Hinge`, `Slider`, `ConeTwist`, and `SixDof` joints inside the same TGS substep loop with deterministic `breakForce`/`breakTorque` evaluation.

## XPBD Soft Bodies

`XpbdSoftBody` runs `substeps` of Extended Position-Based Dynamics for cloth grids and ropes with compliance `alpha / h^2` and bidirectional impulse coupling against rigid bodies in `PhysicsWorld`.
