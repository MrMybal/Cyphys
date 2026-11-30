#!/usr/bin/env python3
"""End-to-end validation runner for Cyphys.

Windows: Release, scalar, shared CySkalyr, Debug and ASan (+ the Cyprisme bridge when CYPRISME_PREFIX
is set). Linux: static and shared CySkalyr.
"""

import os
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
    else:
        for preset in ("portable-tests", "portable-shared-tests"):
            run([cmake, "--preset", preset])
            run([cmake, "--build", str(ROOT / "build" / preset), "--parallel"])
            run([ctest, "--test-dir", str(ROOT / "build" / preset), "--output-on-failure"])

    print("[PASS] All Cyphys validation presets succeeded.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
