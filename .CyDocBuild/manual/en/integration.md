---
id: integration
title: Integrate the library
description: Choose CMake targets and connect engine services.
section: Manual
order: 20
parent: quickstart
revision: 7
---

## Install and consume {#cmake}

After building, install into a prefix of your choice:

```sh
cmake --install build/windows-x64-tests --config Release --prefix build/install
```

Add the absolute installation prefix to the consumer's `CMAKE_PREFIX_PATH`, together with the CySkalyr and CySokl prefixes Cyphys was built with (the same variant: static or shared). In its `CMakeLists.txt`:

```cmake
cmake_minimum_required(VERSION 3.24)
project(MyGame LANGUAGES CXX)
find_package(Cyphys 0.3 CONFIG REQUIRED)
add_executable(MyGame main.cpp)
target_link_libraries(MyGame PRIVATE Cyphys::Cyphys)
```

Alternatively, add the checkout with `add_subdirectory` before linking its targets. Choose `Cyphys::Runtime` when cooking is unnecessary. Installed prefixes are Release builds, like those of CySkalyr and CySokl. For a Debug consumer, build Cyphys from source: `scripts/build_deps.py` builds matching Debug dependencies. Use a consistent C++ toolchain and runtime library.

Cyphys' libraries are static: with a shared CySkalyr, your application loads `cyskalyr` and `cysokl` from their own prefixes. The installed `cyphys_cli` of such a prefix finds them through its run path on Linux, and through copies of `cyskalyr.dll` and `cysokl.dll` next to `cyphys_cli.exe` on Windows. Never put Cyphys' `bin/` folder on your application's `PATH`: Windows would load those copies, refreshed only when Cyphys is reinstalled, instead of the DLLs of the CySkalyr you build against.

## Host services {#host}

Set `PhysicsWorldConfig::jobSystem` to an externally owned `IJobSystem`, or let the world create its own pool. An injected system must outlive the world. `parallelFor` must complete all work before it returns, and each worker index must fit `workerCount()`.

Use `readSnapshot()` to consume published transforms and `debugDraw(IDebugRenderer&)` to feed your renderer. Snapshots are triple-buffered: the simulation never writes into the buffer the consumer holds, so reading never tears or stalls physics. Call `readSnapshot()` from a single consumer thread; the returned view stays valid until that thread calls `readSnapshot()` again. A snapshot is published once per `step()`, so bodies created since the last step appear after the next one. It holds every body, but a step only rewrites the entries of the bodies that changed, so sleeping bodies cost nothing; it is rewritten in full when a body was created or destroyed, and after a call to the non-const `PhysicsWorld::bodies()`, whose writes are not tracked (to read the body arrays, call `bodies()` on a const reference to the world).

Register an `IContactListener` with `setContactListener()` for added, persisted and removed contacts. Keep the listener alive while registered. It may unregister itself, or register another one, from its own callbacks.

## Optional Cyprisme bridge {#bridge}

Install a compatible Cyprisme CMake package separately. In PowerShell, set its prefix before configuring:

```powershell
$env:CYPRISME_PREFIX = (Resolve-Path ../Cyprism/build/install).Path
cmake --preset windows-x64-cyprisme
cmake --build --preset windows-x64-cyprisme --parallel
```

Adapt the relative path to your installation. A generic configuration can instead pass `-DCYPHYS_BUILD_CYPRISME_BRIDGE=ON` and `-DCMAKE_PREFIX_PATH=...`. Link `Cyphys::CyprismeBridge` explicitly and include `cyphys/bridge/CyprismeBridge.h`. See [cooking](doc:cooking#bridge) for asset storage.

## Diagnostic traces {#tracing}

Configure Cyphys with `-DCYPHYS_TRACE=ON` to instrument its own libraries and CLI. CySokl, CySkalyr and Cyprisme are not instrumented by this option. Default OFF builds compile the macros out without evaluating their arguments and link no tracing runtime.

The host owns the process's one CyInsightLib session and supplies the same shared runtime to all instrumented modules. Cyphys reuses host targets or an installed CyInsightLib 0.1.1 package; otherwise CMake retrieves pinned revision `bc844721f2c1be0d037cc506be4f7d0d921329a4` (tag `v0.1.1`) from the public repository. First configuration can therefore need network access even in OFF mode. `FETCHCONTENT_SOURCE_DIR_CYINSIGHTLIB` accepts an offline local checkout.

The library opens no file and starts no application frame. Name threads and bracket frames in the application; join producers before stopping the session. Read live data outside measured work. Scope names start with `Cyphys/`; gauges report active bodies, pairs, manifolds and islands.

An installed ON package also needs a compatible shared runtime package. Windows build executables and the installed CLI receive its DLL; consuming applications deploy their common runtime. An installed OFF package does not require CyInsightLib. The [CLI](doc:cli#tracing) can create a capture on request.
