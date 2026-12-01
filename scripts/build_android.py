#!/usr/bin/env python3
"""Cross-compile helper for Cyphys targeting Android ARM64 (NEON enabled).

CySkalyr and CySokl come from their sibling install prefixes build/install-android-<abi>[-shared].

The Android build and its installed prefix hold the libraries only, on purpose: no command-line tool
(CYPHYS_BUILD_CLI=OFF) and no tests. An Android prefix is for linking Cyphys into an application;
cyphys_cli is built and installed for Windows and Linux. This is not an omission.
"""

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main() -> int:
    parser = argparse.ArgumentParser(description="Build Cyphys for Android ARM64 (libraries only: no cyphys_cli, on purpose)")
    parser.add_argument("--ndk", default=os.environ.get("ANDROID_NDK_HOME", ""), help="Path to Android NDK")
    parser.add_argument("--api", default="28", help="Android API level (default: 28)")
    parser.add_argument("--abi", default="arm64-v8a", help="Android ABI (default: arm64-v8a)")
    parser.add_argument("--build-dir", default=str(ROOT / "build" / "android-arm64"))
    parser.add_argument("--cyskalyr-shared", action="store_true", help="Link the shared CySkalyr / CySokl")
    args = parser.parse_args()

    if not args.ndk:
        print("Error: set ANDROID_NDK_HOME or pass --ndk <path-to-ndk>", file=sys.stderr)
        return 2

    toolchain = Path(args.ndk) / "build" / "cmake" / "android.toolchain.cmake"
    if not toolchain.exists():
        print(f"Error: Android toolchain not found at {toolchain}", file=sys.stderr)
        return 2

    cmake = shutil.which("cmake") or "cmake"
    cfg_cmd = [
        cmake,
        "-S", str(ROOT),
        "-B", args.build_dir,
        "-G", "Ninja",
        f"-DCMAKE_TOOLCHAIN_FILE={toolchain}",
        f"-DANDROID_ABI={args.abi}",
        f"-DANDROID_PLATFORM=android-{args.api}",
        "-DCMAKE_BUILD_TYPE=Release",
        "-DCYPHYS_DETERMINISTIC=ON",
        "-DCYPHYS_ENABLE_SIMD=ON",
        "-DCYPHYS_BUILD_TESTS=OFF",
        "-DCYPHYS_BUILD_CLI=OFF",  # on purpose: no tool in an Android prefix (see the docstring)
        "-DCYPHYS_BUILD_CYPRISME_BRIDGE=OFF",
        f"-DCYPHYS_CYSKALYR_SHARED={'ON' if args.cyskalyr_shared else 'OFF'}",
    ]
    print(">>", " ".join(cfg_cmd), flush=True)
    subprocess.run(cfg_cmd, check=True)
    subprocess.run([cmake, "--build", args.build_dir, "--parallel"], check=True)
    print(f"[PASS] Android {args.abi} build succeeded in {args.build_dir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
