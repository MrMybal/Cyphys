#!/usr/bin/env python3
"""Builds the CySokl and CySkalyr variants that their installed prefixes do not provide.

CySkalyr's install prefixes (../CySkalyr/build/install, install-shared, install-linux...) hold
Release libraries. That is enough everywhere except where the compiler refuses to mix them with
the build being made: MSVC in Debug (debug CRT, iterator debug level) and MSVC with ASan
(annotated containers). For those, this script builds both libraries from the LAST COMMIT of the
sibling checkouts (git archive, never their working tree, which may hold work in progress), out of
tree, into build/deps/<variant>/ of THIS repository, and prints the prefix to pass as
-DCYPHYS_CYSKALYR_PREFIX. Nothing is written inside the CySokl or CySkalyr checkouts. A variant is
rebuilt only when the last commit of either library changed; build/deps/<variant>/commits.txt names
the commits it was built from.

    python scripts/build_deps.py --config Debug
    python scripts/build_deps.py --config Debug --asan
"""

import argparse
import io
import platform
import shutil
import subprocess
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LIBRARIES = ("CySokl", "CySkalyr")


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


def git(repo: Path, *args: str) -> bytes:
    # safe.directory: a checkout may belong to another local account (sandboxed agents).
    return subprocess.run(["git", "-c", f"safe.directory={repo.as_posix()}", "-C", str(repo), *args],
                          check=True, capture_output=True).stdout


def head_commit(repo: Path) -> str:
    return git(repo, "rev-parse", "HEAD").decode().strip()


def export_commit(repo: Path, commit: str, dest: Path) -> None:
    """Writes the tree of `commit` to `dest`; the working tree is never read."""
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    with tarfile.open(fileobj=io.BytesIO(git(repo, "archive", "--format=tar", commit))) as tar:
        tar.extractall(dest, filter="data")


def variant_name(config: str, shared: bool, asan: bool) -> str:
    host = {"Windows": "windows", "Linux": "linux"}.get(platform.system(), platform.system().lower())
    parts = ["cyskalyr", host, config.lower()]
    if shared:
        parts.append("shared")
    if asan:
        parts.append("asan")
    return "-".join(parts)


def needs_own_deps(config: str, asan: bool) -> bool:
    """True where the installed Release prefixes cannot be linked (MSVC debug CRT or ASan)."""
    return platform.system() == "Windows" and (config == "Debug" or asan)


def build_deps(config: str, shared: bool = False, asan: bool = False, cyngine_root: Path | None = None) -> Path:
    """Returns the install prefix holding CySokl and CySkalyr for this variant (building them if needed)."""
    root = (cyngine_root or ROOT.parent).resolve()
    for name in LIBRARIES:
        if not (root / name / "CMakeLists.txt").exists():
            raise SystemExit(f"error: sources not found at {root / name}")
    variant_dir = ROOT / "build" / "deps" / variant_name(config, shared, asan)
    prefix = variant_dir / "prefix"
    stamp = variant_dir / "commits.txt"
    commits = {name: head_commit(root / name) for name in LIBRARIES}
    described = ", ".join(f"{name} {commit[:10]}" for name, commit in commits.items())
    fingerprint = "".join(f"{name} {commit}\n" for name, commit in commits.items())
    if stamp.exists() and stamp.read_text(encoding="utf-8") == fingerprint and \
            (prefix / "lib" / "cmake" / "CySkalyr" / "CySkalyrConfig.cmake").exists():
        print(f"[deps] {variant_dir.name}: up to date ({described})", flush=True)
        return prefix

    print(f"[deps] building {variant_dir.name} into {variant_dir} from {described}", flush=True)
    for stale in (variant_dir / "src", variant_dir / "cysokl", variant_dir / "cyskalyr", prefix, stamp):
        if stale.is_dir():
            shutil.rmtree(stale)
        elif stale.exists():
            stale.unlink()
    cysokl_src = variant_dir / "src" / "CySokl"
    cyskalyr_src = variant_dir / "src" / "CySkalyr"
    export_commit(root / "CySokl", commits["CySokl"], cysokl_src)
    export_commit(root / "CySkalyr", commits["CySkalyr"], cyskalyr_src)

    cmake = find_cmake()
    on = lambda flag: "ON" if flag else "OFF"  # noqa: E731
    run([cmake, "-S", str(cysokl_src), "-B", str(variant_dir / "cysokl"), f"-DCMAKE_BUILD_TYPE={config}",
         "-DCYSOKL_BUILD_TESTS=OFF", "-DCYSOKL_BUILD_EXAMPLES=OFF", "-DCYSOKL_BUILD_MEASUREMENTS=OFF",
         "-DCYSOKL_INSTALL=ON", f"-DCYSOKL_BUILD_SHARED={on(shared)}", f"-DCYSOKL_SANITIZE_ADDRESS={on(asan)}"])
    run([cmake, "--build", str(variant_dir / "cysokl"), "--config", config, "--parallel"])
    run([cmake, "--install", str(variant_dir / "cysokl"), "--config", config, "--prefix", str(prefix)])
    run([cmake, "-S", str(cyskalyr_src), "-B", str(variant_dir / "cyskalyr"), f"-DCMAKE_BUILD_TYPE={config}",
         f"-DCMAKE_PREFIX_PATH={prefix.as_posix()}", "-DCYSKALYR_BUILD_TESTS=OFF", "-DCYSKALYR_BUILD_EXAMPLES=OFF",
         "-DCYSKALYR_BUILD_MEASUREMENTS=OFF", "-DCYSKALYR_INSTALL=ON", f"-DCYSKALYR_BUILD_SHARED={on(shared)}",
         f"-DCYSKALYR_SANITIZE_ADDRESS={on(asan)}", f"-DCySokl_DIR={(prefix / 'lib' / 'cmake' / 'CySokl').as_posix()}"])
    run([cmake, "--build", str(variant_dir / "cyskalyr"), "--config", config, "--parallel"])
    run([cmake, "--install", str(variant_dir / "cyskalyr"), "--config", config, "--prefix", str(prefix)])
    stamp.write_text(fingerprint, encoding="utf-8")
    return prefix


def main() -> int:
    parser = argparse.ArgumentParser(description="Build CySokl + CySkalyr variants into build/deps/")
    parser.add_argument("--config", default="Debug", choices=["Debug", "Release", "RelWithDebInfo"])
    parser.add_argument("--shared", action="store_true", help="shared libraries")
    parser.add_argument("--asan", action="store_true", help="AddressSanitizer")
    parser.add_argument("--cyngine-root", default=None, help="directory holding CySokl/ and CySkalyr/ (default: ..)")
    args = parser.parse_args()
    prefix = build_deps(args.config, args.shared, args.asan, Path(args.cyngine_root) if args.cyngine_root else None)
    print(prefix)
    return 0


if __name__ == "__main__":
    sys.exit(main())
