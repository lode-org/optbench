#!/usr/bin/env python3
"""Build the native runtime that the validation tests load.

The runtime is the GPRidge release this repository records. It holds the
GPRidge source and the shared libraries the tests open: libreadcon_db,
librgsaddle, librgmin and librgpot. libreadcon_db, librgmin and librgpot
use the revision the GPRidge subproject wraps pin. librgsaddle uses
rgsaddle v3.6.0, because the connectivity tests need its ABI.
It lives in build/validation-native of this checkout:

  build/validation-native/source   the GPRidge source
  build/validation-native/lib      the shared libraries

Run it in the validation environment, which carries the compilers:

  pixi run -e validation build-validation-native

A finished runtime is kept. --rebuild builds it again.
"""

from __future__ import annotations

import argparse
import configparser
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request
from pathlib import Path

REPRO = Path(__file__).resolve().parents[1]
RUNTIME = REPRO / "build" / "validation-native"
SOURCE = RUNTIME / "source"
LIB = RUNTIME / "lib"
STAMP = RUNTIME / "runtime.json"

GPRIDGE_URL = "https://github.com/TheochemUI/gpridge.git"
GPRIDGE_TAG = "v2.0.1"
GPRIDGE_REVISION = "9f1c874270098d37cdbb0b8f426f3ab91f7a1259"

# GPRidge v2.0.1 pins rgsaddle v3.4.0, whose ABI 2.82 cannot trace a branch.
# The connectivity tests need ABI 2.85 of major 2, which rgsaddle v3.6.0 has.
RGSADDLE_TAG = "v3.6.0"
RGSADDLE_REVISION = "38bebd24afa377705d9868822750d1fb958b56dc"

CARGO_LIBRARIES = {
    "readcon-db": ("capi", "libreadcon_db.so"),
    "rgsaddle": ("capi", "librgsaddle.so"),
    "rgmin": ("capi", "librgmin.so"),
}
LIBRARIES = ("libreadcon_db.so", "librgsaddle.so", "librgmin.so", "librgpot.so")


def default_source_root(checkout: Path, sibling_of: Path | None = None) -> Path:
    """The GPRidge source when GPR_SOURCE_ROOT is not set.

    A sibling gpr_optim checkout comes first. Without one, the source of the
    in-checkout validation runtime is used when it has been built.
    """
    sibling = (sibling_of or checkout).parent / "gpr_optim"
    if sibling.is_dir():
        return sibling
    runtime_source = checkout / "build" / "validation-native" / "source"
    if (runtime_source / "scripts" / "oracle_stencil.py").is_file():
        return runtime_source
    return sibling


def run(command: list[str], env: dict[str, str], cwd: Path | None = None) -> None:
    print("+ " + " ".join(command), flush=True)
    subprocess.run(command, env=env, cwd=cwd, check=True)


def capture(command: list[str], env: dict[str, str]) -> str:
    return subprocess.run(command, env=env, check=True, capture_output=True, text=True).stdout


def toolchain_env() -> dict[str, str]:
    """The build environment with the compilers of the active prefix."""
    env = dict(os.environ)
    prefix = Path(env.get("CONDA_PREFIX", sys.prefix))
    conda_cc = prefix / "bin" / "x86_64-conda-linux-gnu-cc"
    conda_cxx = prefix / "bin" / "x86_64-conda-linux-gnu-c++"
    if conda_cc.is_file() and conda_cxx.is_file():
        env["CC"] = str(conda_cc)
        env["CXX"] = str(conda_cxx)
    for tool in ("git", "cargo", "meson", "ninja"):
        if shutil.which(tool, path=env.get("PATH")) is None:
            raise SystemExit(
                f"{tool} is not on PATH; run this in the validation environment: "
                "pixi run -e validation build-validation-native"
            )
    if "CC" in env:
        env["CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER"] = env["CC"]
    env["CARGO_BUILD_JOBS"] = env.get("CARGO_BUILD_JOBS", "2")
    env["CARGO_HOME"] = str(RUNTIME / "cargo-home")
    return env


def read_wrap(name: str) -> tuple[str, dict[str, str]]:
    parser = configparser.ConfigParser(interpolation=None)
    parser.read(SOURCE / "subprojects" / f"{name}.wrap", encoding="utf-8")
    section = parser.sections()[0]
    return section, dict(parser[section])


def fetch_source(env: dict[str, str]) -> None:
    if SOURCE.exists():
        shutil.rmtree(SOURCE)
    SOURCE.mkdir(parents=True)
    run(["git", "init", "--quiet", str(SOURCE)], env)
    run(
        [
            "git",
            "-C",
            str(SOURCE),
            "fetch",
            "--quiet",
            "--depth",
            "1",
            GPRIDGE_URL,
            f"refs/tags/{GPRIDGE_TAG}",
        ],
        env,
    )
    run(["git", "-C", str(SOURCE), "checkout", "--quiet", "--detach", "FETCH_HEAD"], env)
    head = capture(["git", "-C", str(SOURCE), "rev-parse", "HEAD"], env).strip()
    if head != GPRIDGE_REVISION:
        raise SystemExit(f"GPRidge {GPRIDGE_TAG} is {head}, expected {GPRIDGE_REVISION}")


def fetch_subproject(name: str, env: dict[str, str]) -> Path:
    kind, wrap = read_wrap(name)
    if name == "rgsaddle":
        wrap = dict(wrap, revision=RGSADDLE_REVISION)
    directory = SOURCE / "subprojects" / name
    if directory.exists():
        shutil.rmtree(directory)
    if kind == "wrap-git":
        directory.mkdir(parents=True)
        run(["git", "init", "--quiet", str(directory)], env)
        run(
            [
                "git",
                "-C",
                str(directory),
                "fetch",
                "--quiet",
                "--depth",
                "1",
                wrap["url"],
                wrap["revision"],
            ],
            env,
        )
        run(["git", "-C", str(directory), "checkout", "--quiet", "--detach", "FETCH_HEAD"], env)
    elif kind == "wrap-file":
        archive = RUNTIME / "downloads" / wrap["source_filename"]
        archive.parent.mkdir(parents=True, exist_ok=True)
        if not archive.is_file():
            with urllib.request.urlopen(wrap["source_url"], timeout=180) as response:
                archive.write_bytes(response.read())
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        if digest != wrap["source_hash"]:
            raise SystemExit(f"{archive.name} sha256 {digest} differs from its wrap")
        unpack = RUNTIME / "downloads" / name
        if unpack.exists():
            shutil.rmtree(unpack)
        with tarfile.open(archive) as bundle:
            bundle.extractall(unpack, filter="data")
        shutil.move(str(unpack / wrap["directory"]), str(directory))
    else:
        raise SystemExit(f"{name}.wrap is a {kind}, which this build does not read")
    patches = [item.strip() for item in wrap.get("diff_files", "").split(",") if item.strip()]
    for patch in patches:
        run(
            ["git", "apply", str(SOURCE / "subprojects" / "packagefiles" / patch)],
            env,
            cwd=directory,
        )
    return directory


def build_cargo(name: str, features: str, library: str, env: dict[str, str]) -> None:
    directory = fetch_subproject(name, env)
    target = RUNTIME / "cargo-target" / name
    run(
        [
            "cargo",
            "build",
            "--manifest-path",
            str(directory / "Cargo.toml"),
            "--target-dir",
            str(target),
            "--release",
            "--locked",
            "--lib",
            "--features",
            features,
        ],
        env,
    )
    shutil.copy2(target / "release" / library, LIB / library)


def build_rgpot(env: dict[str, str]) -> None:
    directory = fetch_subproject("rgpot", env)
    build = RUNTIME / "rgpot-build"
    if build.exists():
        shutil.rmtree(build)
    run(
        [
            "meson",
            "setup",
            str(build),
            str(directory),
            "--buildtype=release",
            "-Ddefault_library=shared",
            "-Dwith_fortran_pots=disabled",
            "-Dwith_tests=false",
        ],
        env,
    )
    run(["ninja", "-C", str(build), "-j", env["CARGO_BUILD_JOBS"]], env)
    found = sorted(build.rglob("librgpot.so"))
    if len(found) != 1:
        raise SystemExit(f"expected one librgpot.so in {build}, found {len(found)}")
    shutil.copy2(found[0].resolve(), LIB / "librgpot.so")


def is_built() -> bool:
    if not STAMP.is_file():
        return False
    stamp = json.loads(STAMP.read_text(encoding="utf-8"))
    return (
        stamp.get("source_revision") == GPRIDGE_REVISION
        and stamp.get("rgsaddle_revision") == RGSADDLE_REVISION
        and all((LIB / name).is_file() for name in LIBRARIES)
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--rebuild", action="store_true", help="build the runtime again")
    args = parser.parse_args()
    if is_built() and not args.rebuild:
        print(f"native validation runtime is built: {RUNTIME}")
        return 0
    env = toolchain_env()
    if STAMP.exists():
        STAMP.unlink()
    LIB.mkdir(parents=True, exist_ok=True)
    fetch_source(env)
    for name, (features, library) in CARGO_LIBRARIES.items():
        build_cargo(name, features, library, env)
    build_rgpot(env)
    stamp = {
        "source_url": GPRIDGE_URL,
        "source_tag": GPRIDGE_TAG,
        "source_revision": GPRIDGE_REVISION,
        "rgsaddle_tag": RGSADDLE_TAG,
        "rgsaddle_revision": RGSADDLE_REVISION,
        "libraries": {
            name: hashlib.sha256((LIB / name).read_bytes()).hexdigest() for name in LIBRARIES
        },
    }
    STAMP.write_text(json.dumps(stamp, indent=2) + "\n", encoding="utf-8")
    print(f"native validation runtime is built: {RUNTIME}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
