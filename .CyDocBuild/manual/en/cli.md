---
id: cli
title: Command-line workflows
description: Cook, inspect and exercise scenes with cyphys_cli.
section: Manual
order: 80
parent: cooking
revision: 1
---

## Locate the executable {#run}

`CYPHYS_BUILD_CLI` is ON by default. The Windows test preset writes `build/windows-x64-tests/Release/cyphys_cli.exe`. Commands below assume it is on PATH; in PowerShell, use `./cyphys_cli.exe` from its directory.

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
