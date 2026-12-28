"""Build an ASE-linked Wales OPTIM from the public source tarball.

gcc, g++, gfortran and cmake come from the system, and so do BLAS and LAPACK,
because WITH_MYBLAS and WITH_MYLAPACK are off. The Debian packages are
cmake, g++, gfortran, libblas-dev and liblapack-dev.
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import tarfile
import urllib.request
from pathlib import Path

SOURCE_URL = "https://www-wales.ch.cam.ac.uk/svn.tar.bz2"
SOURCE_BYTES = 122840760
SOURCE_SHA256 = "4903b8ee817716e3d9ceb760fa4a651326e6618f98ae9d5cb5933a3f582d3183"
CMAKE_FLAGS = (
    "-DCMAKE_BUILD_TYPE=Release",
    "-DCMAKE_C_COMPILER=gcc",
    "-DCMAKE_CXX_COMPILER=g++",
    "-DCMAKE_Fortran_COMPILER=gfortran",
    "-DWITH_ALIGN=OFF",
    "-DWITH_MYBLAS=OFF",
    "-DWITH_MYLAPACK=OFF",
    "-DWITH_OPENMP=OFF",
    "-DWITH_AMBER9=no",
    "-DWITH_CHARMM35=no",
    "-DWITH_AMH=no",
)
RELAY_MARK = b"fmlip_relay.py"
# gfortran 10 and later reject the argument mismatches in this tree.
FORTRAN_FLAGS = "-fallow-argument-mismatch"


def compiler_env() -> dict[str, str]:
    """Use GCC. The default c++ can be Clang, which cannot link libstdc++."""
    env = os.environ.copy()
    for key, command in (("FC", "gfortran"), ("CC", "gcc"), ("CXX", "g++")):
        found = shutil.which(command)
        if found is None:
            raise RuntimeError(f"{command} is required to build OPTIM and was not found")
        env[key] = found
    return env


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch_source(archive: Path) -> Path:
    """Return the pinned tarball, downloading it when the cache is empty."""
    archive.parent.mkdir(parents=True, exist_ok=True)
    if not archive.is_file():
        partial = archive.with_suffix(archive.suffix + ".partial")
        urllib.request.urlretrieve(SOURCE_URL, partial)
        partial.replace(archive)
    size = archive.stat().st_size
    if size != SOURCE_BYTES:
        raise RuntimeError(f"{archive} is {size} bytes, expected {SOURCE_BYTES}")
    digest = sha256_file(archive)
    if digest != SOURCE_SHA256:
        raise RuntimeError(f"{archive} sha256 is {digest}, expected {SOURCE_SHA256}")
    return archive


def guard_vanished_lbfgs_curvature(source: Path) -> None:
    """Keep the second LBFGS update finite when the curvature is zero.

    A collinear band can have a vanished DNEB gradient. ``YS`` is already
    kept off zero. ``YY`` was not, and ``DIAG=YS/YY`` wrote non-finite images.
    """
    path = source / "NEB" / "lbfgs.F90"
    text = path.read_text()
    guard = "               IF (ABS(YY).LT.1.0D-20) YY=SIGN(1.0D-20,YY)\n"
    old = "               DIAG=YS/YY\n"
    if guard in text:
        return
    if old not in text:
        raise RuntimeError(f"{path} has no DIAG=YS/YY update")
    path.write_text(text.replace(old, guard + old, 1))


def stop_newneb_band_on_its_rms(source: Path) -> None:
    """Stop the top-level NEWNEB band on the RMS value written after NEWNEB.

    keywords.F90 reads that value into RMSTOLNN. NEBBFGS stops on RMSTOL, and
    only CONNECT copies one into the other, so the band stopped on the 0.01
    library default. KEYNEB, which OPTIM.F90 uses, exports both names.
    """
    path = source / "OPTIM.F90"
    text = path.read_text()
    assignment = "RMSTOL=RMSTOLNN\n"
    if assignment in text:
        return
    call = r"^( *)CALL NEWNEB\("
    patched, calls = re.subn(call, rf"\g<1>{assignment}\g<0>", text, flags=re.MULTILINE)
    if calls == 0:
        raise RuntimeError(f"{path} has no NEWNEB call")
    path.write_text(patched)


def build(prefix: Path, jobs: int) -> Path:
    """Configure and build OPTIM, and return the ASE-linked executable."""
    prefix.mkdir(parents=True, exist_ok=True)
    archive = fetch_source(prefix / "svn.tar.bz2")
    source_root = prefix / "src"
    source = source_root / "wales" / "OPTIM" / "source"
    if not (source / "CMakeLists.txt").is_file():
        source_root.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archive, "r:bz2") as bundle:
            bundle.extractall(source_root)
    if not (source / "CMakeLists.txt").is_file():
        raise RuntimeError(f"{source} has no CMakeLists.txt")
    guard_vanished_lbfgs_curvature(source)
    stop_newneb_band_on_its_rms(source)
    build_dir = prefix / "build"
    if build_dir.exists():
        shutil.rmtree(build_dir)
    build_dir.mkdir(parents=True)
    compilers = compiler_env()
    subprocess.run(
        [
            "cmake",
            *CMAKE_FLAGS,
            f"-DCMAKE_Fortran_FLAGS={FORTRAN_FLAGS}",
            str(source),
        ],
        cwd=build_dir,
        env=compilers,
        check=True,
    )
    subprocess.run(
        ["cmake", "--build", str(build_dir), "--target", "OPTIM", "-j", str(jobs)],
        env=compilers,
        check=True,
    )
    binary = build_dir / "OPTIM"
    if not binary.is_file():
        raise RuntimeError(f"OPTIM was not written to {binary}")
    if RELAY_MARK not in binary.read_bytes():
        raise RuntimeError(f"{binary} does not contain the ASE relay path")
    installed = prefix / "OPTIM"
    shutil.copy2(binary, installed)
    installed.chmod(0o755)
    return installed


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build ASE-linked Wales OPTIM.")
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--jobs", type=int, required=True)
    args = parser.parse_args(argv)
    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")
    binary = build(args.prefix.resolve(), args.jobs)
    print(binary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
