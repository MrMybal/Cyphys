# Determinism in Cyphys

Cyphys enforces **bit-for-bit PC determinism** (`stateHash64(1 thread) == stateHash64(N threads)` and `SIMD == Scalar`) when `CYPHYS_DETERMINISTIC=ON` (default).

## Rules Enforced

1. **Strict IEEE-754 Compilation**:
   - MSVC: `/fp:strict` (no FMA contraction, no reassociation).
   - Clang/GCC: `-fno-fast-math -ffp-contract=off` (and `-mno-fma` on AVX2/AVX-512 translation units).
   - Approximate hardware instructions (`rcp`, `rsqrt`) are never used.
2. **Canonical Thread-Independent Ordering**:
   - Broad-phase pairs are sorted by `(minBodyId, maxBodyId)` and deduplicated.
   - Narrow-phase runs in parallel into per-worker buffers, then merges and canonically sorts manifolds by `(bodyA, bodyB, featureId)`.
   - `IslandBuilder` uses deterministic union-find keeping the smallest body index as canonical root and preserves slot-order iteration.
   - Independent islands share no mutable dynamic bodies and execute safely in parallel via `IJobSystem::parallelFor`.
   - Warm-start cache lookup and write-back run sequentially in canonical manifold order.
3. **SIMD Bit-Exact Parity**:
   - `mulAddFloat` separates multiply and add (zero implicit FMA).
   - `dotFloat` uses a fixed 8-lane accumulator tree `((s0+s1)+(s2+s3))+((s4+s5)+(s6+s7))` identical across `Scalar`, `SSE2`, `AVX2`, `AVX-512`, and `NEON`.
   - `intersectRayAabb4/8` uses identical IEEE-754 slab min/max logic with NaN-free safe inverse directions.
4. **Canonical State Hashing**:
   - `Hasher64` canonicalizes `-0.0f` / `-0.0` to `+0.0` before hashing bit patterns.
   - Covered by `tests/DeterminismRegression.cpp` over 1000 frames (1T vs 4T vs 8T) and `scripts/verify_simd.py`.
