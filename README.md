<table width="100%">
  <tr>
    <td width="300" align="left" valign="top">
      <a href="Documentation/Documentation.html#/en/overview">Offline manual</a><br>
      <a href="https://github.com/MrMybal/Cyphys">Repository</a><br><br>
      <sub>README</sub><br>
      <a href="README.md">English</a> · <a href="README.fr.md">Français</a>
    </td>
    <td width="400" align="center" valign="middle"><strong>Cyphys</strong></td>
    <td width="300" align="right" valign="top">
      <p><sub>Library license</sub><br><a href="LICENSE"><strong>MIT</strong></a></p>
      <p><sub>Version</sub><br><a href="VERSION.md"><strong>0.4.0</strong></a><br><sub>C++20 sources</sub></p>
    </td>
  </tr>
</table>

<h1 align="center">Cyphys</h1>

**Standalone C++20 3D physics engine** for game, engine and tool developers. Cyphys separates simulation, shape cooking and optional integrations, with no graphics dependency.

> **0.4.0** — Read the [version notes and limitations](VERSION.md). No Alpha, Beta or Stable designation is currently established.

## Using Cyphys

Create a `PhysicsWorld`, add bodies and advance the simulation with a fixed timestep. Query Simple, Complex or Visibility shapes for movement, hitscan and occlusion. Export transforms to your engine through `readSnapshot()` and implement `IDebugRenderer` for diagnostic drawing.

- `Cyphys::Runtime`: rigid bodies, TGS Soft, CCD, joints, characters, ragdolls, vehicles, XPBD and fracture systems.
- `Cyphys::Cook`: convex hulls, BVH4/BVH8 meshes and the `.cyphys` binary codec.
- Global `double` positions, local `float` solving and `LocalPhysicsGrid` for moving interiors.
- Scalar/SSE2/AVX2/AVX-512/NEON dispatch according to the architecture and CPU capabilities.
- Optional `Cyphys::CyprismeBridge` for cooking shapes from Cyprisme assets.

Cyphys uses Cyngine's frame and unit, like every Cyngine library: +X forward, +Y right, +Z up (left-handed), 1 unit = 1 cm. Masses are in kg and times in s, so velocities are in cm/s, gravity is (0, 0, -981) cm/s², forces are in kg·cm/s² (1 N = 100), torques in kg·cm²/s² (1 N·m = 10⁴), moments of inertia in kg·cm² and densities in kg/cm³ (water: 10⁻³). `cyphys/core/Units.h` lists every derived unit.

Determinism requires `CYPHYS_DETERMINISTIC=ON`, identical inputs and a fixed timestep; it is not a guarantee across all architectures and compilers. `CYPHYS_DETERMINISTIC=OFF` keeps the same compiler options and runs the hot paths on CySkalyr's `cyskalyr::fast` functions: faster, and the same from run to run and for every thread count on one build, but not bit-exact across builds or machines ([docs/Determinism.md](docs/Determinism.md)).

---

## Installation

Prerequisites: a C++20 compiler, CMake 3.24 or later and, on Windows, Visual Studio 2022 with C++ tools. Runtime and Cook build on [CySkalyr](https://github.com/MrMybal/CySkalyr) 0.12.0 (Cyngine's maths) and [CySokl](https://github.com/MrMybal/CySokl) 0.3.1 (its foundation library). CMake finds them, in this order, in `CYPHYS_CYSKALYR_PREFIX` (one prefix holding both), in `CySkalyr_DIR` / `CMAKE_PREFIX_PATH`, or in the install prefixes of sibling `CySkalyr/` and `CySokl/` checkouts (`build/install`, `install-shared`, `install-linux`...). CyInsightLib headers are reused from the host or an installed package, otherwise fetched from its [public repository](https://github.com/MrMybal/CyInsightLib) at a pinned revision (0.1.1) (also when tracing is OFF).

```sh
git clone https://github.com/MrMybal/Cyphys.git
cd Cyphys
cmake --preset windows-x64-tests
cmake --build --preset windows-x64-tests --parallel
ctest --test-dir build/windows-x64-tests -C Release --output-on-failure
cmake --install build/windows-x64-tests --config Release --prefix build/install
```

With Cyngine's Clang (clang-cl 23.1.7 and Ninja from `../CyngineCore/Toolchains`, installed by `cybuild tools install`), the presets `windows-x64-clang` (deterministic) and `windows-x64-clang-fast` (`CYPHYS_DETERMINISTIC=OFF`) build the tests the same way; their tests run with `ctest --test-dir build/windows-x64-clang`.

In your consuming project:

```cmake
find_package(Cyphys CONFIG REQUIRED)
target_link_libraries(MyGame PRIVATE Cyphys::Cyphys)
```

Add the absolute `build/install` path to `CMAKE_PREFIX_PATH` when configuring the consumer, together with the CySkalyr and CySokl prefixes Cyphys was built with (same flavour, static or shared: one copy of each per process). You can also integrate this repository with `add_subdirectory`.

### Other configurations and examples

The `portable` and `portable-tests` presets use Ninja and a C++20 compiler; `windows-x64-shared` and `portable-shared-tests` link the shared CySkalyr and CySokl. The installed CySkalyr prefixes hold Release libraries: the MSVC `windows-x64-debug` and `windows-x64-asan` presets use variants that `python scripts/build_deps.py --config Debug [--asan]` builds into `build/deps/` from the last commit of the sibling checkouts (`scripts/build.py` and `scripts/validate.py` do it themselves). `scripts/build_android.py` requires the Android NDK.

To build the four examples, add `-DCYPHYS_BUILD_EXAMPLES=ON` at configure time. The CLI provides `cook`, `inspect`, `bench` and `verify-determinism`.

For the Cyprisme bridge, set `CYPRISME_PREFIX` to its installation prefix before using `windows-x64-cyprisme`, or pass `--with-cyprisme --cyprisme-prefix` to `scripts/build.py`.

### Diagnostic traces

Enable `-DCYPHYS_TRACE=ON`, then run `cyphys_cli --trace=capture.cytrace bench --frames=120`. The application owns the common CyInsightLib session; only Cyphys implementations are instrumented. OFF builds do not link the tracing runtime. See the [integration and deployment guide](docs/Tracing.md).

### Manual

Download or clone the repository, then open [Documentation/Documentation.html](Documentation/Documentation.html#/en/overview) on your computer, keeping the entire `Documentation/` folder. The reader works directly from local files. GitHub displays the HTML source; it does not run the reader in its file view.

---

## License

[MIT License](LICENSE) — Copyright © 2026 MrMybal CyberAlien.

| Library · source | License · terms | Use / scope |
| --- | --- | --- |
| [Cyphys](https://github.com/MrMybal/Cyphys) | [MIT](LICENSE) | Runtime, Cook, CLI and examples. |
| [CyInsightLib](https://github.com/MrMybal/CyInsightLib) | [MIT](third_party/licenses/CyInsightLib.txt) | Build-time macro headers; optional shared runtime with `CYPHYS_TRACE=ON`. |
| [CyDoc 0.2.0](https://github.com/MrMybal/CyDoc) | [MIT and reader notices](Documentation/DocData/licenses/CyDoc-MIT.txt) | Manual generation and distributed reader; independent of the C++ engine. |
| [marked](https://github.com/markedjs/marked), [PrismJS](https://github.com/PrismJS/prism), [esbuild](https://github.com/evanw/esbuild) | [Full license texts](Documentation/DocData/licenses/) | Build-time Markdown, highlighting and bundling; pinned by the documentation lockfile. |
| [CySkalyr](https://github.com/MrMybal/CySkalyr), [CySokl](https://github.com/MrMybal/CySokl) | MIT in their packages | Required external dependencies of Runtime and Cook, not vendored. |
| [Cyprisme](https://github.com/MrMybal/Cyprism) | MIT in the compatible Cyprisme package | Optional external dependency, not vendored; required only for the bridge. |

Full notices accompany the reader and relevant packages. Your standard library and compiler retain their toolchain terms.

## References

- [English manual](Documentation/Documentation.html#/en/overview) · [Manuel français](Documentation/Documentation.html#/fr/overview).
- [CMake integration and contracts](docs/ConsumerHandoff.md) · [Architecture](docs/Architecture.md).
- [Version notes and limitations](VERSION.md) · [Issue tracker](https://github.com/MrMybal/Cyphys/issues).
