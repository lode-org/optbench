"""Build GPRidge v1.6.0 gprn and gprd with the pixi scalapack toolchain."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
from pathlib import Path

SOURCE_URL = "https://github.com/TheochemUI/gpridge.git"
TAG = "v1.6.0"
COMMIT = "aa8b77a609b1e3c67f5877c79307d26897cf6e72"
PIXI_ENV = "scalapack"
PIXI_TASK = "build-scalapack-real"
CBINDGEN_TASK = "install-cbindgen"
BUILD_DIR = "build-scalapack-real"
MESON_TESTS = "-Dwith_tests=true"


def _git(source: Path, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", str(source), *args],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()


def checkout(source: Path) -> Path:
    if not (source / ".git").exists():
        source.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "--branch", TAG, SOURCE_URL, str(source)], check=True)
    _git(source, "checkout", "--detach", COMMIT)
    head = _git(source, "rev-parse", "HEAD")
    if head != COMMIT:
        raise RuntimeError(f"{source} is {head}, expected GPRidge {TAG} {COMMIT}")
    _git(source, "submodule", "update", "--init", "--recursive")
    return source


def build(prefix: Path, jobs: int) -> Path:
    source = checkout(prefix / "src")
    pixi = (source / "pixi.toml").read_text(encoding="utf-8")
    task = pixi.split(f"[feature.{PIXI_ENV}.tasks.{PIXI_TASK}]", 1)
    if len(task) != 2 or MESON_TESTS not in task[1].split("[feature.", 1)[0]:
        raise RuntimeError(f"pixi {PIXI_TASK} does not set {MESON_TESTS}")
    env = dict(os.environ)
    env["SLURM_CPUS_PER_TASK"] = str(int(jobs))
    subprocess.run(
        [
            "pixi",
            "install",
            "--manifest-path",
            str(source / "pixi.toml"),
            "--environment",
            PIXI_ENV,
        ],
        check=True,
        env=env,
    )
    # The build task calls cbindgen and does not install it itself.
    for name in (CBINDGEN_TASK, PIXI_TASK):
        subprocess.run(
            [
                "pixi", "run",
                "--manifest-path", str(source / "pixi.toml"),
                "--environment", PIXI_ENV,
                name,
            ],
            check=True,
            env=env,
            cwd=source,
        )
    build_dir = source / BUILD_DIR
    for name in ("gprn", "gprd"):
        if not (build_dir / name).is_file():
            raise RuntimeError(f"{build_dir / name} was not built")
    engine = (
        build_dir / "subprojects" / "rgpot" / "CppCore" / "rgpot" / "UmaPot" / "libuma_engine.so"
    )
    if not engine.is_file():
        subprocess.run(
            [
                "pixi", "run",
                "--manifest-path", str(source / "pixi.toml"),
                "--environment", PIXI_ENV,
                "ninja",
                "-C",
                BUILD_DIR,
                "-j",
                str(int(jobs)),
                "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so",
            ],
            check=True,
            env=env,
            cwd=source,
        )
    if not engine.is_file():
        raise RuntimeError(f"{engine} was not built")
    (prefix / "env.sh").write_text(
        f"export GPR_NATIVE_BUILD={build_dir}\n"
        f"export GPR_SOURCE_ROOT={source}\n"
        f"export GPR_UMA_ENGINE={engine}\n",
        encoding="utf-8",
    )
    (prefix / "build.json").write_text(
        json.dumps(
            {
                "release": TAG,
                "commit": COMMIT,
                "toolchain": f"pixi {PIXI_ENV} {PIXI_TASK}",
                "meson": MESON_TESTS,
                "build": str(build_dir),
                "source": str(source),
                "engine": str(engine),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    return build_dir


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build GPRidge v1.6.0 with pixi scalapack.")
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--jobs", type=int, required=True)
    args = parser.parse_args(argv)
    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")
    print(build(args.prefix.resolve(), args.jobs))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
