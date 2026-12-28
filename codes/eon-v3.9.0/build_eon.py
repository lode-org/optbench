"""Build eOn 3.9.0 ``eonclient`` and its rgpot 3.8.0 ``libuma_engine.so``.

eOn has no wrap for Eigen, so Eigen 3 must be installed. On Debian and
Ubuntu that is ``libeigen3-dev``.
"""

from __future__ import annotations

import argparse
import importlib.util
import os
import re
import shutil
import subprocess
from pathlib import Path

SOURCE_URL = "https://github.com/TheochemUI/eOn.git"
EON_TAG = "v3.9.0"
EON_COMMIT = "05c0205de1918527d72c6ab01142cfbf013a75b1"
EON_VERSION = "3.9.0"
# eOn 3.9.0 pins rgpot 3.7.0, whose UmaPot calls
# AOTIModelContainerRunner::update_constant_buffer_from_blob. Torch 2.8 has
# no such member. rgpot 3.8.0 builds the same UmaPot against torch 2.8.
RGPOT_SHIPPED = "672aef430855036125c902ace024756d682e180a"
RGPOT_REVISION = "ebe4346d770cc1fa0b4ccfe2bfbfad20ed70232d"
EON_RGPOT_PATCHES = (
    "rgpot-capnp-includes.patch",
    "rgpot-lj-row-forces.patch",
    "rgpot-windows-link-whole.patch",
    "rgpot-windows-flang-rt.patch",
    "rgpot-cache-open.patch",
    "rgpot-cache-hash.patch",
    "rgpot-gromacs-include-dir.patch",
)
# rgpot 3.8.0 already has the cache-open, cache-hash, gromacs-include-dir and
# windows-link-whole changes. lj-row-forces does not apply and touches only LJPot.
RGPOT_PATCHES = ("rgpot-capnp-includes.patch", "rgpot-windows-flang-rt.patch")
TORCH_VERSION = "2.8.0"
# eonclient and libuma_engine.so link one Cap'n Proto, and eOn loads the
# engine RTLD_GLOBAL. 1.4.0 is the release of the campaign runtime.
CAPNP_VERSION = "1.4.0"
# eOn 3.9.0 requires Meson 1.8 and rgpot 3.8.0 requires 1.10.
MESON_MIN = (1, 10, 0)
# eOn 3.9.0 wraps rgsafemath 0.10.1, whose Cargo.toml requires rustc 1.89.
RUSTC_MIN = (1, 89, 0)
ENGINE = Path("subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so")
INSTALLED_ENGINE = Path("lib/libuma_engine.so")
MESON_OPTIONS = (
    "--buildtype=release",
    "--wrap-mode=forcefallback",
    "-Dwith_mpi=disabled",
    "-Dwith_rgpot_mpi=disabled",
    "-Dwith_gprd=disabled",
    "-Dwith_serve=false",
    "-Dwith_pyeonclient=false",
    "-Dwith_tests=false",
    "-Dwith_rgmin=disabled",
    "-Dwith_rgconf=disabled",
    "-Dwith_lapacke=disabled",
    "-Dwith_chemfiles=disabled",
    "-Dwith_rgsafemath=enabled",
    "-Dstdpar=none",
    "-Dnative_arch=false",
    "-Dfast_math=false",
    "-Drgpot:with_uma=true",
)
_RELEASE = re.compile(r"(\d+)\.(\d+)\.(\d+)")


def version_tuple(text: str) -> tuple[int, int, int] | None:
    """The first ``major.minor.patch`` in ``text``."""
    match = _RELEASE.search(text)
    return None if match is None else (int(match[1]), int(match[2]), int(match[3]))


def _shown(version: tuple[int, int, int] | None) -> str:
    return "missing" if version is None else ".".join(str(part) for part in version)


def _output(argv: list[str], env: dict[str, str] | None = None) -> str:
    return subprocess.run(argv, env=env, check=True, capture_output=True, text=True).stdout


def _probe(argv: list[str], env: dict[str, str]) -> tuple[int, int, int] | None:
    try:
        proc = subprocess.run(argv, env=env, check=False, capture_output=True, text=True)
    except OSError:
        return None
    return version_tuple(proc.stdout) if proc.returncode == 0 else None


def parse_rustup_toolchains(text: str) -> list[tuple[tuple[int, int, int], str]]:
    """``(version, name)`` of each release toolchain in ``rustup toolchain list``."""
    found = []
    for line in text.splitlines():
        words = line.split()
        version = version_tuple(words[0]) if words else None
        if version is not None:
            found.append((version, _shown(version)))
    return found


def choose_rust_toolchain(
    current: tuple[int, int, int] | None, available: list[tuple[tuple[int, int, int], str]]
) -> str | None:
    """The rustup toolchain to select, or None when ``current`` or no toolchain will do."""
    if current is not None and current >= RUSTC_MIN:
        return None
    usable = [item for item in available if item[0] >= RUSTC_MIN]
    return max(usable)[1] if usable else None


def require_rustc(env: dict[str, str]) -> None:
    """Select, or install with rustup, a toolchain when the default rustc is too old."""
    current = _probe(["rustc", "--version"], env)
    if current is not None and current >= RUSTC_MIN:
        return
    need = _shown(RUSTC_MIN)
    rustup = shutil.which("rustup", path=env.get("PATH"))
    if rustup is None:
        raise RuntimeError(f"eOn {EON_TAG} needs rustc {need} or newer, found {_shown(current)}")
    listed = parse_rustup_toolchains(_output([rustup, "toolchain", "list"], env))
    chosen = choose_rust_toolchain(current, listed)
    if chosen is None:
        _output([rustup, "toolchain", "install", need, "--profile", "minimal"], env)
        chosen = need
    env["RUSTUP_TOOLCHAIN"] = chosen
    found = _probe(["rustc", "--version"], env)
    if found is None or found < RUSTC_MIN:
        raise RuntimeError(f"rustup toolchain {chosen} gives rustc {_shown(found)}, not {need}")


def prepare_env() -> dict[str, str]:
    """GCC, Meson and rustc for the eOn 3.9.0 wraps.

    The default c++ can be Clang, which cannot link libstdc++.
    """
    env = os.environ.copy()
    for key, command in (("CC", "gcc"), ("CXX", "g++"), ("FC", "gfortran")):
        found = shutil.which(command, path=env.get("PATH"))
        if found is None:
            raise RuntimeError(f"{command} is required to build eOn and was not found")
        env[key] = found
    meson = _probe(["meson", "--version"], env)
    if meson is None or meson < MESON_MIN:
        raise RuntimeError(f"eOn {EON_TAG} needs Meson {_shown(MESON_MIN)}, found {_shown(meson)}")
    require_rustc(env)
    return env


def require_capnp(env: dict[str, str]) -> str:
    """The Cap'n Proto library directory, after the version check."""
    found = _output(["pkg-config", "--modversion", "capnp"], env).strip()
    if found != CAPNP_VERSION:
        raise RuntimeError(f"pkg-config capnp is {found}, expected {CAPNP_VERSION}")
    return _output(["pkg-config", "--variable=libdir", "capnp"], env).strip()


def torch_root() -> Path:
    """The torch package of this Python, the one that rescored the saddles."""
    spec = importlib.util.find_spec("torch")
    if spec is None or spec.origin is None:
        raise RuntimeError("this Python has no torch; libuma_engine.so links it")
    root = Path(spec.origin).parent
    match = re.search(
        r"^__version__\s*=\s*['\"]([^'\"]+)", (root / "version.py").read_text(), re.MULTILINE
    )
    found = match.group(1) if match else "unknown"
    if found.split("+")[0] != TORCH_VERSION:
        raise RuntimeError(f"torch {found} at {root}, expected {TORCH_VERSION}")
    return root


def fetch_source(source: Path) -> Path:
    """A fresh checkout of the pinned release commit.

    A subproject downloaded by an earlier build would outlive a wrap change.
    """
    if source.exists():
        shutil.rmtree(source)
    _output(["git", "init", "--quiet", str(source)])
    _output(["git", "-C", str(source), "fetch", "--depth", "1", SOURCE_URL, f"refs/tags/{EON_TAG}"])
    _output(["git", "-C", str(source), "checkout", "--quiet", "--detach", "FETCH_HEAD"])
    head = _output(["git", "-C", str(source), "rev-parse", "HEAD"]).strip()
    if head != EON_COMMIT:
        raise RuntimeError(f"eOn {EON_TAG} resolved to {head}, expected {EON_COMMIT}")
    return source


def pin_rgpot(source: Path) -> None:
    """Point the eOn rgpot wrap at rgpot 3.8.0 with the patches that still apply."""
    wrap = source / "subprojects" / "rgpot.wrap"
    text = wrap.read_text()
    revision = f"revision = {RGPOT_SHIPPED}\n"
    patches = "diff_files = " + ", ".join(EON_RGPOT_PATCHES) + "\n"
    if text.count(revision) != 1 or text.count(patches) != 1:
        raise RuntimeError(f"{wrap} is not the rgpot wrap of eOn {EON_TAG}")
    text = text.replace(revision, f"revision = {RGPOT_REVISION}\n")
    text = text.replace(patches, "diff_files = " + ", ".join(RGPOT_PATCHES) + "\n")
    wrap.write_text(text)


def _own_run_path_env() -> dict[str, str]:
    """The environment without LD_LIBRARY_PATH, so a binary loads by its own run path."""
    return {key: value for key, value in os.environ.items() if key != "LD_LIBRARY_PATH"}


def _require_loadable(path: Path) -> None:
    listing = _output(["ldd", str(path)], _own_run_path_env())
    missing = [line.strip() for line in listing.splitlines() if "not found" in line]
    if missing:
        raise RuntimeError(f"{path} cannot load {missing}")


def build(prefix: Path, jobs: int) -> tuple[Path, Path]:
    """Configure, build and install, and return eonclient and libuma_engine.so."""
    prefix.mkdir(parents=True, exist_ok=True)
    env = prepare_env()
    capnp_lib = require_capnp(env)
    # meson install drops the rpath it found for capnp but keeps an LDFLAGS rpath.
    flags = env.get("LDFLAGS", "")
    env["LDFLAGS"] = f"{flags} -Wl,-rpath,{capnp_lib}".strip()
    env["RGPOT_TORCH_ROOT"] = str(torch_root())
    source = fetch_source(prefix / "src")
    pin_rgpot(source)
    build_dir = prefix / "build"
    install = prefix / "install"
    for stale in (build_dir, install):
        if stale.exists():
            shutil.rmtree(stale)
    subprocess.run(
        ["meson", "setup", str(build_dir), str(source), f"--prefix={install}", *MESON_OPTIONS],
        env=env,
        check=True,
    )
    rgpot = _output(["git", "-C", str(source / "subprojects" / "rgpot"), "rev-parse", "HEAD"])
    if rgpot.strip() != RGPOT_REVISION:
        raise RuntimeError(f"rgpot is {rgpot.strip()}, expected {RGPOT_REVISION}")
    # meson install needs every default target, not only eonclient.
    subprocess.run(["meson", "compile", "-C", str(build_dir), "-j", str(jobs)], env=env, check=True)
    subprocess.run(["meson", "install", "-C", str(build_dir), "--no-rebuild"], env=env, check=True)
    built = build_dir / ENGINE
    if not built.is_file():
        raise RuntimeError(f"{built} was not built")
    # rgpot installs no engine as a subproject. The copy keeps its run path.
    engine = install / INSTALLED_ENGINE
    engine.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(built, engine)
    binary = install / "bin" / "eonclient"
    for path in (binary, engine):
        if not path.is_file():
            raise RuntimeError(f"{path} was not installed")
        _require_loadable(path)
    proc = subprocess.run(
        [str(binary), "--version"],
        env=_own_run_path_env(),
        capture_output=True,
        text=True,
        check=False,
    )
    reported = proc.stdout.split()
    if proc.returncode != 0 or not reported or reported[0] != EON_VERSION:
        raise RuntimeError(
            f"{binary} --version gave {reported[:1]} with return code {proc.returncode}, "
            f"expected {EON_VERSION}: {proc.stderr.strip()}"
        )
    return binary, engine


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build eOn 3.9.0 and its UMA engine.")
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--jobs", type=int, required=True)
    args = parser.parse_args(argv)
    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")
    for path in build(args.prefix.resolve(), args.jobs):
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
