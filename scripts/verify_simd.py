#!/usr/bin/env python3
"""Verifies strict bit-exact SIMD vs Scalar parity across all available CPU backends."""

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


def extract_hash(output: str) -> str:
    m = re.search(r"hash=(0x[0-9a-fA-F]+)", output)
    if not m:
        raise RuntimeError(f"Could not parse stateHash from output:\n{output}")
    return m.group(1).lower()


def main() -> int:
    cmake = find_tool("cmake")
    if os.name == "nt":
        simd_dir = ROOT / "build" / "windows-x64-tests"
        scalar_dir = ROOT / "build" / "windows-x64-scalar"
        subprocess.run([cmake, "--preset", "windows-x64-tests"], cwd=ROOT, check=True)
        subprocess.run([cmake, "--build", str(simd_dir), "--config", "Release", "--parallel"], cwd=ROOT, check=True)
        subprocess.run([cmake, "--preset", "windows-x64-scalar"], cwd=ROOT, check=True)
        subprocess.run([cmake, "--build", str(scalar_dir), "--config", "Release", "--parallel"], cwd=ROOT, check=True)
        simd_math = simd_dir / "Release" / "cyphys_math_lwc_regression.exe"
        simd_queries = simd_dir / "Release" / "cyphys_queries_visibility_regression.exe"
        simd_det = simd_dir / "Release" / "cyphys_determinism_regression.exe"
        scalar_det = scalar_dir / "Release" / "cyphys_determinism_regression.exe"
    else:
        simd_dir = ROOT / "build" / "portable-tests"
        scalar_dir = ROOT / "build" / "portable-scalar"
        subprocess.run([cmake, "--preset", "portable-tests"], cwd=ROOT, check=True)
        subprocess.run([cmake, "--build", str(simd_dir), "--parallel"], cwd=ROOT, check=True)
        subprocess.run([cmake, "-S", str(ROOT), "-B", str(scalar_dir), "-G", "Ninja",
                        "-DCMAKE_BUILD_TYPE=Release", "-DCYPHYS_ENABLE_SIMD=OFF", "-DCYPHYS_BUILD_TESTS=ON"],
                       cwd=ROOT, check=True)
        subprocess.run([cmake, "--build", str(scalar_dir), "--parallel"], cwd=ROOT, check=True)
        simd_math = simd_dir / "cyphys_math_lwc_regression"
        simd_queries = simd_dir / "cyphys_queries_visibility_regression"
        simd_det = simd_dir / "cyphys_determinism_regression"
        scalar_det = scalar_dir / "cyphys_determinism_regression"

    subprocess.run([str(simd_math)], check=True)
    subprocess.run([str(simd_queries)], check=True)

    out_simd = subprocess.check_output([str(simd_det)], text=True)
    out_scalar = subprocess.check_output([str(scalar_det)], text=True)
    h_simd = extract_hash(out_simd)
    h_scalar = extract_hash(out_scalar)

    if h_simd != h_scalar:
        print(f"[FAIL] SIMD vs Scalar determinism mismatch: SIMD={h_simd} vs Scalar={h_scalar}", file=sys.stderr)
        return 1

    print(f"[PASS] Bit-exact SIMD vs Scalar parity verified (hash={h_simd})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
