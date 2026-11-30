#!/usr/bin/env python3
"""Portable build helper for Cyphys (presets, CySkalyr flavour, optional CyprismeBridge, install)."""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def find_cmake() -> str:
    found = shutil.which("cmake")
    if found:
        return found
    vs_cmake = Path(
        r"C:\Program Files\Microsoft Visual Studio\2022\Community\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
    )
    if vs_cmake.exists():
        return str(vs_cmake)
    raise RuntimeError("cmake executable not found in PATH or Visual Studio 2022")


def run(cmd: list[str]) -> None:
    print(">>", " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=ROOT, check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Build Cyphys")
    parser.add_argument("--preset", default="windows-x64-tests" if os.name == "nt" else "portable-tests")
    parser.add_argument("--config", default="Release")
    parser.add_argument("--with-cyprisme", action="store_true", help="Enable Cyphys::CyprismeBridge")
    parser.add_argument("--cyprisme-prefix", default=os.environ.get("CYPRISME_PREFIX", ""))
    parser.add_argument("--install-prefix", default="", help="Optional cmake --install destination")
    parser.add_argument("--cyskalyr-shared", action="store_true",
                        help="Link the shared CySkalyr / CySokl (CYPHYS_CYSKALYR_SHARED=ON)")
    parser.add_argument("--cyskalyr-prefix", default=None,
                        help="Install prefix holding CySkalyr and CySokl (default: the sibling checkouts, "
                             "or build/deps/ for the Debug and ASan presets)")
    args = parser.parse_args()

    # The Debug and ASan presets point at build/deps/ variants: build them when missing.
    if args.cyskalyr_prefix is None and os.name == "nt" and             (args.preset.endswith("-debug") or args.preset.endswith("-asan")):
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from build_deps import build_deps
        build_deps("Debug", asan=args.preset.endswith("-asan"))

    cmake = find_cmake()
    cfg_cmd = [cmake, "--preset", args.preset]
    if args.cyskalyr_shared:
        cfg_cmd += ["-DCYPHYS_CYSKALYR_SHARED=ON"]
    if args.cyskalyr_prefix:
        cfg_cmd += [f"-DCYPHYS_CYSKALYR_PREFIX={args.cyskalyr_prefix}"]
    if args.with_cyprisme:
        cfg_cmd += ["-DCYPHYS_BUILD_CYPRISME_BRIDGE=ON"]
        if args.cyprisme_prefix:
            cfg_cmd += [f"-DCMAKE_PREFIX_PATH={args.cyprisme_prefix}"]
    run(cfg_cmd)

    build_dir = ROOT / "build" / args.preset
    build_cmd = [cmake, "--build", str(build_dir), "--parallel"]
    if os.name == "nt":
        build_cmd += ["--config", args.config]
    run(build_cmd)

    if args.install_prefix:
        inst_cmd = [cmake, "--install", str(build_dir), "--prefix", args.install_prefix]
        if os.name == "nt":
            inst_cmd += ["--config", args.config]
        run(inst_cmd)
    return 0


if __name__ == "__main__":
    sys.exit(main())
