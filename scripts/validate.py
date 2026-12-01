#!/usr/bin/env python3
"""End-to-end validation runner for Cyphys.

Windows: Release, scalar, shared CySkalyr, Debug and ASan (+ the Cyprisme bridge when CYPRISME_PREFIX
is set). Linux: static and shared CySkalyr.

Every Release preset is also installed into build/<preset>/install-check and the installation is checked:
the version the package announces to CMake, the installed tool (`cyphys_cli --version`) and, on Linux,
`ldd` on the tool and on every installed shared library (a dependency that cannot be found fails).
"""

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def find_tool(name: str) -> str:
    found = shutil.which(name)
    if found:
        return found
    vs_bin = Path(
        r"C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin"
    ) / f"{name}.exe"
    if vs_bin.exists():
        return str(vs_bin)
    raise RuntimeError(f"{name} not found")


def run(cmd: list[str]) -> None:
    print(">>", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)


def asan_runtime_env(build_dir: Path) -> dict[str, str]:
    """PATH with the MSVC folder holding clang_rt.asan_dynamic, the one of the compiler that built `build_dir`."""
    env = dict(os.environ)
    for compiler_file in (build_dir / "CMakeFiles").glob("*/CMakeCXXCompiler.cmake"):
        for line in compiler_file.read_text(encoding="utf-8").splitlines():
            if line.startswith('set(CMAKE_CXX_COMPILER "'):
                env["PATH"] = str(Path(line.split('"')[1]).parent) + os.pathsep + env.get("PATH", "")
                return env
    return env


def project_version() -> str:
    match = re.search(r"project\(Cyphys VERSION ([0-9.]+)", (ROOT / "CMakeLists.txt").read_text(encoding="utf-8"))
    if not match:
        raise RuntimeError("project(Cyphys VERSION ...) not found in CMakeLists.txt")
    return match.group(1)


def check_install(cmake: str, build_dir: Path, config: str | None) -> None:
    """Installs `build_dir` beside it and checks the package version, the installed tool and its libraries."""
    version = project_version()
    prefix = build_dir / "install-check"
    shutil.rmtree(prefix, ignore_errors=True)
    cmd = [cmake, "--install", str(build_dir), "--prefix", str(prefix)]
    if config:
        cmd += ["--config", config]
    run(cmd)

    failures = []
    config_version = next(prefix.glob("lib*/cmake/Cyphys/CyphysConfigVersion.cmake"), None)
    announced = None
    if config_version:
        match = re.search(r'set\(PACKAGE_VERSION "([0-9.]+)"\)', config_version.read_text(encoding="utf-8"))
        announced = match.group(1) if match else None
    print(f"   CMake package version: {announced}", flush=True)
    if announced != version:
        failures.append(f"CyphysConfigVersion.cmake announces {announced}, the project is {version}")

    tool = prefix / "bin" / ("cyphys_cli.exe" if os.name == "nt" else "cyphys_cli")
    if tool.exists():
        result = subprocess.run([str(tool), "--version"], capture_output=True, text=True)
        output = (result.stdout + result.stderr).strip()
        print(f"   {tool.name} --version: {output} (exit {result.returncode})", flush=True)
        if result.returncode != 0 or output != f"cyphys_cli {version}":
            failures.append(f"the installed tool does not run as expected: {output!r}, exit {result.returncode}")
    else:
        print("   no installed tool (CYPHYS_BUILD_CLI=OFF)", flush=True)

    if os.name != "nt":
        binaries = [tool] if tool.exists() else []
        binaries += sorted(p for p in prefix.rglob("*.so*") if p.is_file() and not p.is_symlink())
        for binary in binaries:
            result = subprocess.run(["ldd", str(binary)], capture_output=True, text=True)
            missing = [line.strip() for line in result.stdout.splitlines() if "not found" in line]
            print(f"   ldd {binary.relative_to(prefix)}: {'missing ' + ', '.join(missing) if missing else 'all found'}",
                  flush=True)
            if result.returncode != 0 or missing:
                failures.append(f"ldd {binary.relative_to(prefix)}: {', '.join(missing) or result.stderr.strip()}")

    if failures:
        raise RuntimeError("installation check failed for " + str(build_dir) + ":\n  " + "\n  ".join(failures))
    print(f"[PASS] installation of {build_dir.name} checked", flush=True)


def main() -> int:
    cmake = find_tool("cmake")
    ctest = find_tool("ctest")

    if os.name == "nt":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from build_deps import build_deps

        # MSVC Debug and ASan need CySokl / CySkalyr built the same way (scripts/build_deps.py).
        build_deps("Debug")
        build_deps("Debug", asan=True)
        presets = [
            ("windows-x64-tests", "Release"),
            ("windows-x64-scalar", "Release"),
            ("windows-x64-shared", "Release"),
            ("windows-x64-debug", "Debug"),
            ("windows-x64-asan", "Debug"),
        ]
        cyprisme_prefix = os.environ.get("CYPRISME_PREFIX", "")
        if cyprisme_prefix and Path(cyprisme_prefix).is_dir():
            presets.append(("windows-x64-cyprisme", "Release"))
        for preset, config in presets:
            build_dir = ROOT / "build" / preset
            run([cmake, "--preset", preset])
            run([cmake, "--build", str(build_dir), "--config", config, "--parallel"])
            env = asan_runtime_env(build_dir) if preset.endswith("asan") else None
            print(">>", ctest, "--test-dir", str(build_dir), "-C", config, flush=True)
            subprocess.run([ctest, "--test-dir", str(build_dir), "-C", config, "--output-on-failure"],
                           cwd=ROOT, check=True, env=env)
            if config == "Release":
                check_install(cmake, build_dir, config)
    else:
        for preset in ("portable-tests", "portable-shared-tests"):
            run([cmake, "--preset", preset])
            run([cmake, "--build", str(ROOT / "build" / preset), "--parallel"])
            run([ctest, "--test-dir", str(ROOT / "build" / preset), "--output-on-failure"])
            check_install(cmake, ROOT / "build" / preset, None)

    print("[PASS] All Cyphys validation presets succeeded.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
