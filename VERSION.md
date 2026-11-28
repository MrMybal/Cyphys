# Cyphys 0.1.0

Source version: **0.1.0**. No Alpha, Beta or Stable designation is established for this version.

## Available in the source tree

- Standalone C++20 Runtime and Cook targets, a CLI, examples and CMake package exports.
- Rigid bodies, collision shapes and queries, TGS Soft solving, CCD and joints.
- Large World Coordinates, moving local grids and runtime SIMD dispatch.
- Character, ragdoll, vehicle, XPBD cloth/rope and fracture systems.
- Optional integration with Cyprisme and a bilingual offline manual generated with CyDoc 0.2.0.

## Known limitations

- Windows x64 is the locally exercised build target. Other build paths exist; this version's documentation does not certify Linux, macOS or Android execution.
- Determinism depends on strict floating-point settings, identical scene inputs and a fixed timestep. Cross-architecture or cross-compiler parity is not promised.
- ARM64EC is explicitly rejected by CMake. No Unreal plugin is shipped in this repository.
- The Cyprisme bridge requires a separately installed compatible Cyprisme package.
- No bug-by-bug list accompanies these notes. Consult the [issue tracker](https://github.com/MrMybal/Cyphys/issues) for reports.
