---
id: cli
title: Command-line workflows
description: Cook, inspect and exercise scenes with cyphys_cli.
section: Manual
order: 80
parent: cooking
revision: 3
---

## Locate the executable {#run}

`CYPHYS_BUILD_CLI` is ON by default. The Windows test preset writes `build/windows-x64-tests/Release/cyphys_cli.exe`. Commands below are run from its directory (in PowerShell, `./cyphys_cli.exe`); `cyphys_cli --version` prints its version. Do not add the `bin/` folder of an installed shared-CySkalyr prefix to `PATH` (see [integration](doc:integration#cmake)).

## Cook and inspect {#cook}

```sh
cyphys_cli cook demo-box box.cyphys --mode=convex
cyphys_cli inspect box.cyphys
cyphys_cli cook demo-grid grid.cyphys --mode=mesh
cyphys_cli cook model.obj model.cyphys --mode=mesh
```

The demo inputs let you try the pipeline without external assets. The OBJ reader supports vertex positions and simple face indices; it is not a complete material or scene importer. Keep production import requirements in your asset pipeline.

`inspect` decodes a `.cyphys` shape and displays information. Handle corrupt or unsupported files as errors rather than reusing them as valid geometry.

## Run scenes {#scenes}

```sh
cyphys_cli bench --bodies=500 --frames=120 --threads=4
cyphys_cli verify-determinism --frames=300 --threads=4
```

`bench` runs a generated scene and prints timing and a state hash. Compare timings under controlled conditions; they are not published performance guarantees. `verify-determinism` compares serial and worker-pool runs and reports a matching or differing hash.

Use positive body, frame and thread counts. Run without arguments for your binary's exact usage. For a determinism mismatch, compare build settings and inputs; see [troubleshooting](doc:troubleshooting#determinism).

## Capture a trace {#tracing}

With a binary built using `CYPHYS_TRACE=ON`, place the option before the command:

```sh
cyphys_cli --trace=capture.cytrace bench --frames=120 --threads=4
```

The CLI owns the session, names its main thread and brackets simulated steps with frames. The capture also includes Cyphys worker scopes. `cook`, `inspect` and `verify-determinism` accept the option. If tracing cannot start, the error is displayed and the command continues. An OFF binary rejects the explicit request with exit code 2. See [integration](doc:integration#tracing) for the shared runtime.
