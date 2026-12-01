# Determinism in Cyphys

Cyphys enforces **bit-for-bit PC determinism** (`stateHash64(1 thread) == stateHash64(N threads)` and `SIMD == Scalar`) when `CYPHYS_DETERMINISTIC=ON` (default).

## Rules Enforced

1. **Strict IEEE-754 Compilation**:
   - MSVC: `/fp:strict` (no FMA contraction, no reassociation).
   - Clang/GCC: `-fno-fast-math -ffp-contract=off` (and `-mno-fma` on the AVX2 translation unit; not on AVX-512, where `avx512f` implies FMA and `-mno-fma` would disable AVX-512 itself).
   - These flags only cover Cyphys' own translation units. The maths are CySkalyr's (`cyskalyr::Vec3`, `Quat`, `RigidTransform`...), whose own headers and library carry the same guarantees; the inline arithmetic left in Cyphys' public headers (`InertiaTensor`) is wrapped in `cyphys/core/FpStrictBegin.h` / `FpStrictEnd.h`: consumers compiled with `/fp:fast` or `-ffast-math` get a compile error, MSVC evaluates the inline math with `float_control(precise)`, and Clang with `#pragma clang fp contract(off)` inside a `float_control(push/pop)` pair, which restores the consumer's own state afterwards. Clang ignores these pragmas under `-ffp-contract=fast`: consumers must use the default (`on`), `off` or `fast-honor-pragmas`.
   - Approximate hardware instructions (`rcp`, `rsqrt`) are never used.
   - Transcendental functions never go through the C runtime (MSVC's UCRT picks FMA3 code paths at runtime depending on the CPU): Cyphys calls `cyskalyr::sin`, `cos`, `tan`, `atan`, `atan2`, `asin`, `acos`, which are bit-identical on every machine.
2. **Canonical Thread-Independent Ordering**:
   - Broad-phase pairs are sorted by `(minBodyId, maxBodyId)` and deduplicated.
   - Narrow-phase runs in parallel into per-chunk buffers (fixed 16-pair chunks of the sorted pair list, independent of the worker count) and concatenates them in chunk order. No sort is needed, ties between several manifolds of one pair (compound children, mesh triangles) cannot be reordered, and Cyphys does not depend on `IJobSystem` worker indices for correctness.
   - `IslandBuilder` uses deterministic union-find keeping the smallest body index as canonical root and preserves slot-order iteration.
   - Independent islands share no mutable dynamic bodies and execute safely in parallel via `IJobSystem::parallelFor`.
   - Warm-start cache lookup and write-back run sequentially in canonical manifold order.
3. **SIMD Bit-Exact Parity**:
   - Batch operations are CySkalyr's kernels (`intersectAabbs` for the ray against the children of a BVH node, `boundsOfPoints`), which give the same bits on every instruction set.
   - Cyphys keeps one kernel of its own, the 8-box overlap test of a BVH8 node where AVX2 runs (faster there than `cyskalyr::overlapAabbs`, which runs elsewhere). It only compares, with the same rule as `cyskalyr::overlaps` (touching boxes overlap): the same triangles in the same order on every machine, checked by `tests/MathAndLwcRegression.cpp`.
4. **Canonical State Hashing**:
   - `Hasher64` canonicalizes `-0.0f` / `-0.0` to `+0.0` before hashing bit patterns.
   - Covered by `tests/DeterminismRegression.cpp` over 1000 frames (1T vs 4T vs 8T) and `scripts/verify_simd.py`.
