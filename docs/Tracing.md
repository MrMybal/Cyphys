# Cyphys tracing with CyInsightLib

Cyphys instruments its own Runtime, Cook, optional Cyprisme bridge and CLI implementations. CySokl, CySkalyr and Cyprisme are not instrumented by this integration. No public Cyphys header contains tracing macros.

## Configure

```sh
cmake --preset windows-x64-tests -DCYPHYS_TRACE=ON
cmake --build --preset windows-x64-tests --parallel
build/windows-x64-tests/Release/cyphys_cli --trace=capture.cytrace bench --frames=120 --threads=4
```

Place `--trace=...` immediately before the command. It also works with `cook`, `inspect` and `verify-determinism`. A failed capture start is reported to stderr and the command continues. A binary built with `CYPHYS_TRACE=OFF` rejects an explicit capture request with exit code 2.

The default is `CYPHYS_TRACE=OFF`. Only the SDK headers are linked in that mode, macros and their arguments disappear, and Cyphys binaries have no dependency on the tracing runtime. Rebuild the library to change its mode; enabling tracing in a host cannot instrument a prebuilt OFF library.

The integration first reuses the host's `CyInsightLib::Headers` and `CyInsightLib::CyInsightLib` targets, then tries an installed `CyInsightLib 0.1.0` package. Otherwise FetchContent retrieves the official private repository at revision `fc67532b4e4d4a848820e537b594ccb003ef3895`, as specified by the [integration guide](https://github.com/MrMybal/CyInsightLib/blob/main/docs/Integration.md). Use Git's credential manager, never credentials in URLs or CMake files. The first configuration can require network access even with tracing OFF.

For an offline source checkout, set `FETCHCONTENT_SOURCE_DIR_CYINSIGHTLIB` to its absolute path. No dependency source is patched. FetchContent options are scoped to a function so they do not change the host's `BUILD_SHARED_LIBS` or instrument its other libraries.

## One runtime and a host-owned session

Tracing ON requires a shared runtime. If the application provides CyInsightLib before `add_subdirectory(Cyphys)`, Cyphys reuses it. All instrumented DLLs/plugins must resolve the same runtime file. The library never starts/stops a session, writes a capture or emits application frame boundaries.

```cpp
#include <cyphys/Cyphys.h>
#include <CyInsightLib/CyInsight.hpp>
#include <iostream>

int main() {
    cyi::Session session;
    cyi::Config config;
    config.file = "physics.cytrace";
    std::string error;
    if (!session.Start(config, error)) std::cerr << error << '\n';
    CYI_THREAD_NAME("Main");
    {
        cyphys::PhysicsWorld world;
        for (uint64_t frame = 0; frame < 60; ++frame) {
            CYI_FRAME_BEGIN(frame);
            world.step(1.0f / 60.0f);
            CYI_FRAME_END();
        }
    } // World-owned workers join before Stop.
    session.Stop();
}
```

Link the application to `Cyphys::Cyphys` and `CyInsightLib::CyInsightLib`; use compatible compiler, ABI and CRT variants. For injected job systems, join external producers before stopping/destroying the session or unloading modules. Read live data with `session.Read()` from the control/UI thread, outside measured work. With `background_thread=false`, call `Pump()` from that thread.

Scope names start with `Cyphys/`. They cover world stepping, CCD, broad/narrow phase, island building/solving, worker batches, queries, cooking/codecs, local grids, joints, characters, vehicles, ragdolls, skeletal physics, XPBD and fracture. Gauges report active bodies, broad-phase pairs, contact manifolds and active islands. Per-contact arithmetic is deliberately not instrumented.

## Install and deploy

The installed CMake package exposes `Cyphys_TRACE_ENABLED`. OFF packages require no CyInsightLib package at consumption time. ON packages resolve `CyInsightLib 0.1.0` with `find_dependency` unless the host already supplies its runtime target. Install the SDK separately with the same revision and compatible configuration; its exported targets are not bundled into Cyphys' package.

Windows build executables and the installed CLI receive a copy of the shared tracing DLL beside them. A consuming application owns deployment of its one common DLL. Linux uses the SDK's shared library and application run path; Android packages one compatible shared runtime per ABI. Cross-platform tracing deployment must be exercised on each target.

CyInsightLib's MIT notice is retained under `third_party/licenses/` and installed under `share/Cyphys/licenses/`. Capture files are ignored by Git; keep them with local diagnostic output.

## Verify

`cyphys_trace_integration` runs in both modes. ON verifies a host-owned session, worker scopes, live data, counters/frames, a complete `.cytrace` reread and unchanged simulation hashes; OFF checks that macro arguments are not evaluated. Run the normal regressions in both configurations as well.
