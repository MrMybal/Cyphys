#!/usr/bin/env python3
"""End-to-end validation runner for Cyphys (Standalone + Scalar + CyprismeBridge + CLI + Install)."""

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


def main() -> int:
    cmake = find_tool("cmake")
    ctest = find_tool("ctest")

    if os.name == "nt":
        presets = ["windows-x64-tests", "windows-x64-scalar"]
        cyprisme_prefix = os.environ.get("CYPRISME_PREFIX", "")
        if cyprisme_prefix and Path(cyprisme_prefix).is_dir():
            presets.append("windows-x64-cyprisme")
        for preset in presets:
            run([cmake, "--preset", preset])
            run([cmake, "--build", str(ROOT / "build" / preset), "--config", "Release", "--parallel"])
            run([ctest, "--test-dir", str(ROOT / "build" / preset), "-C", "Release", "--output-on-failure"])
    else:
        run([cmake, "--preset", "portable-tests"])
        run([cmake, "--build", str(ROOT / "build" / "portable-tests"), "--parallel"])
        run([ctest, "--test-dir", str(ROOT / "build" / "portable-tests"), "--output-on-failure"])

    print("[PASS] All Cyphys validation presets succeeded.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
