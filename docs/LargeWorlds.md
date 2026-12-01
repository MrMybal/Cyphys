# Large World Coordinates (LWC) & `LocalPhysicsGrid`

## Global Double Precision + Local Float32 SIMD Speed

- **Global World Storage**: `BodyStorage` stores positions as 64-byte aligned `double` SoA arrays (`posX[]`, `posY[]`, `posZ[]`), and `MultiLayerBroadPhase` uses `cyskalyr::DAabb` (`double`).
- **Sector Coordinates**: CySkalyr's `lwc/Sectors.h` (`cyskalyr::SectorCoord`, `sectorOf`, `sectorOrigin`, sectors of 65 536 cm) gives integer sectors with local `cyskalyr::DVec3` offsets for exact astronomical distances (`> 10^8` km).
- **Island-Relative Float32 Solving**:
  - Each `Island` has an origin (`Island::origin`, `cyskalyr::DVec3`): its canonical root body's world position.
  - Narrow-phase and `TgsSoftSolver` project relative coordinates into `float32` (`cyskalyr::toCameraRelative(pose, origin)`), delivering full SIMD performance with sub-millimeter precision even at `10^8` km (`10^11` m) from the world origin.

## `LocalPhysicsGrid` (Nested Moving Frames)

Spaceships, trains, or giant elevators can instantiate a `LocalPhysicsGrid`:

- Advances its global `cyskalyr::WorldRigidTransform` (translation in `double`) (e.g. `20,000 m/s` at `10^8` km).
- Runs its internal `PhysicsWorld` centered at `(0, 0, 0)` with optional fictitious inertial acceleration `-R_grid^T * a_grid * inertialTransferFactor`.
- Seamlessly transfers rigid bodies between the grid and the global world via `transferBodyToWorld()` and `transferBodyFromWorld()`, conserving world position, orientation, linear velocity (`v_grid + w_grid x r + R_grid * v_local`), and angular velocity (`w_grid + R_grid * w_local`).
