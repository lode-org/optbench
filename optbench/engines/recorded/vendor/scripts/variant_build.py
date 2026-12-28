#!/usr/bin/env python3
"""Configure and build a variant in a fresh build directory; write its record.

usage: variant_build.py --source SOURCE.json --prefix DIR --repro DIR --config VARIANT.yaml --out BUILD.json

The build directory is <worktree>/build/<variant>. An existing directory is
renamed aside (never reused, never deleted), so a build always starts from
nothing. The toolchain is the pinned prefix environment, entered through
scripts/native_environment.sh. The record keeps the compilers, tool versions,
meson options, the revisions of the subproject wraps and a digest of the
environment's package list, so a build can be compared with another.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shlex
import subprocess
import tempfile
import sys
import time
import tomllib
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from variant_source import source_preparation_lock  # noqa: E402
from source_wraps import ensure, runtime_wrap_names  # noqa: E402

DEFAULT_OPTIONS = {
    "buildtype": "release", "do_install": "false", "with_tests": "true", "with_python": "false",
    "linalg_backend": "scalapack", "use_openblas": "true", "use_mpi": "true", "use_readcon": "true",
    "use_readcon_db": "enabled", "use_capnp": "true", "use_hdf5": "true", "use_rgpot_uma": "true",
    "use_rgpot_metatomic": "true", "use_rgpot_mopac": "true",
}
DEFAULT_TARGETS = [
    "libgpr_engine.so", "gprn", "gprd", "tests/test_gpneb", "tests/test_atomic_dimer", "tests/test_gpr",
    "tests/test_measured_curvature", "tests/test_stencil_index", "tests/test_rgmin_lbfgs", "tests/test_readcon_loader",
    "tests/test_rgmin_objective", "tests/test_scg", "test_gprn_cli", "tests/test_engine_potential",
    "tests/test_engine_registry", "tests/test_engine_parity", "tests/test_neb_acquisition_policy",
    "tests/test_canonical_triangular", "tests/libfake_engine.so", "engine_parity",
    "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so",
]


def shell(repro: Path, prefix: Path, script: str, cwd: Path) -> str:
    """Run bash with the pinned toolchain environment loaded."""
    env = dict(os.environ, GPR_ENV_PREFIX=str(prefix), GPR_REPRO_ROOT=str(repro))
    command = (f"set -euo pipefail; source {shlex.quote(str(Path.home() / '.cargo/env'))} 2>/dev/null || true; "
               f"source {shlex.quote(str(repro / 'scripts/native_environment.sh'))}; "
               "unset CARGO_ENCODED_RUSTFLAGS; export RUSTFLAGS='-C link-arg=-fuse-ld=bfd'; " + script)
    done = subprocess.run(["bash", "-c", command], cwd=cwd, env=env, text=True, capture_output=True)
    log_root = cwd / "build" / "command-logs"
    log_root.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", suffix=".json", prefix="command-",
                                     dir=log_root, delete=False) as stream:
        json.dump({"command": command, "cwd": str(cwd), "exit_code": done.returncode,
                   "stdout": done.stdout, "stderr": done.stderr}, stream, indent=2)
        stream.write("\n")
        log_path = stream.name
    if done.returncode != 0:
        sys.stderr.write(done.stdout + done.stderr)
        raise SystemExit(f"build step failed (exit {done.returncode}); complete record: {log_path}")
    return done.stdout


def meson_value(value) -> str:
    """A string or a list of strings as a Meson machine-file value."""
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(meson_value(item) for item in value) + "]"
    return "'" + str(value).replace("\\", "\\\\").replace("'", "\\'") + "'"


def configure(repro: Path, prefix: Path, script: str, worktree: Path) -> str:
    """Populate Meson subprojects before another variant consumes them."""
    with source_preparation_lock(worktree.parent):
        return shell(repro, prefix, script, worktree)


def package_digest(prefix: Path) -> str:
    entries = sorted(p.name for p in (prefix / "conda-meta").glob("*.json"))
    return hashlib.sha256("\n".join(entries).encode()).hexdigest()


def saddle_provenance(manifest: Path) -> dict:
    """Record the exact Rust runtime inputs and its locked dependency graph."""
    lockfile = manifest.with_name("Cargo.lock")
    manifest_bytes = manifest.read_bytes()
    lock_bytes = lockfile.read_bytes()
    package = tomllib.loads(manifest_bytes.decode())
    lock = tomllib.loads(lock_bytes.decode())
    return {
        "manifest_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "lockfile_sha256": hashlib.sha256(lock_bytes).hexdigest(),
        "package": package["package"],
        "features": ["capi"], "default_features": True, "locked": True,
        "feature_definitions": package.get("features", {}),
        "locked_packages": [{key: entry[key] for key in ("name", "version", "source", "checksum")
                             if key in entry} for entry in lock["package"]],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--repro", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--suites", type=Path,
                        help="suite file whose binaries join the default targets")
    args = parser.parse_args()
    source = json.loads(args.source.read_text())
    variant = yaml.safe_load(args.config.read_text())["variant"]
    for field in ("name", "revision"):
        if field in variant and variant[field] != source[field]:
            raise SystemExit(f"variant_build: {field} differs between source record and variant config")
    build_cfg = variant.get("build", {}) or {}
    options = dict(DEFAULT_OPTIONS, **{k: str(v).lower() for k, v in (build_cfg.get("meson_options") or {}).items()})
    explicit_targets = "targets" in build_cfg
    if explicit_targets:
        targets = list(build_cfg["targets"])
    else:
        # Every binary a suite runs is a default target, so the suite file
        # stays the one list of what a variant tests.
        suites = (yaml.safe_load(args.suites.read_text())["suites"]
                  if args.suites is not None else {})
        targets = list(DEFAULT_TARGETS)
        for suite in suites.values():
            # A suite names its binary, or a command whose {build}/ tokens
            # are build outputs.
            needed = ([suite["binary"]] if "binary" in suite else
                      [token[len("{build}/"):] for token in suite.get("command", [])
                       if token.startswith("{build}/")])
            targets.extend(t for t in needed if t not in targets)
    jobs = int(build_cfg.get("jobs", 12))
    worktree = Path(source["worktree"])
    wrap_names = runtime_wrap_names(worktree, [entry["name"] for entry in source["wraps"]])
    with source_preparation_lock(worktree.parent):
        wraps = ensure(worktree, wrap_names)
    fallbacks = [entry["name"] for entry in wraps]
    name = source["name"]
    build_dir = worktree / "build" / name
    if build_dir.exists():
        build_dir.rename(build_dir.with_name(f"{name}.stale.{int(time.time())}"))
    build_dir.parent.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix
    native = build_dir.parent / f"{name}.native.ini"
    binaries = {key: f"{prefix}/bin/x86_64-conda-linux-gnu-{tool}"
                for key, tool in (("c", "cc"), ("cpp", "c++"), ("fortran", "gfortran"))}
    # build.native_binaries names further compilers, or replaces one: a
    # device backend needs `cuda`, and may need the host C++ compiler its
    # Kokkos installation was built with. A value is a path or a command.
    binaries.update(build_cfg.get("native_binaries") or {})
    native.write_text("[binaries]\n" + "".join(
        f"{key} = {meson_value(value)}\n" for key, value in binaries.items()))
    define = " ".join(f"-D{k}={v}" for k, v in sorted(options.items()))
    fallback_flags = (" --force-fallback-for=" + shlex.quote(",".join(fallbacks))) if fallbacks else ""
    configure(args.repro, prefix, f"meson setup {shlex.quote(str(build_dir))} --native-file {shlex.quote(str(native))}{fallback_flags} {define}", worktree)
    fixture = shell(args.repro, prefix,
                    f"ninja -C {shlex.quote(str(build_dir))} -t targets all | grep -o '^[^:]*escape_runtime_fixture[^:]*\\.so' | head -1",
                    worktree).strip()
    skipped = []
    if not explicit_targets:
        # The default list is the superset of the repository's tests; a tree
        # without one of them skips it here, is recorded, and the matching
        # suite fails on its missing binary. An explicit list is strict.
        known = shell(args.repro, prefix, f"ninja -C {shlex.quote(str(build_dir))} -t targets all", worktree)
        names = {line.split(":", 1)[0].strip() for line in known.splitlines()}
        skipped = [t for t in targets if t not in names]
        targets = [t for t in targets if t in names]
    all_targets = targets + ([fixture] if fixture else [])
    shell(args.repro, prefix, f"ninja -C {shlex.quote(str(build_dir))} -j {jobs} " + " ".join(map(shlex.quote, all_targets)), worktree)
    # The saddle library is a cargo cdylib the packager copies; ninja does not build it.
    # The drivers load its C API by symbol name, which the crate exports only
    # under its capi feature; without it the cdylib carries only the symbols of
    # its dependencies and the runtime record reports no kappa dimer support.
    saddle_manifest = worktree / "subprojects/rgsaddle-headers/Cargo.toml"
    # Each variant owns its compiled runtime and intermediate objects.
    saddle_target = build_dir / "rgsaddle-target"
    saddle_library = saddle_target / "release/librgsaddle.so"
    saddle_build = saddle_provenance(saddle_manifest)
    saddle_command = f"cargo build --release --locked --features capi --manifest-path {shlex.quote(str(saddle_manifest))} --target-dir {shlex.quote(str(saddle_target))}"
    shell(args.repro, prefix, saddle_command, worktree)
    if saddle_provenance(saddle_manifest) != saddle_build:
        raise SystemExit("rgsaddle build changed its manifest or lockfile")
    saddle_build["command"] = saddle_command
    saddle_build["source"] = next((entry for entry in wraps
                                  if entry["name"] == "rgsaddle-headers"), None)
    if not saddle_library.is_file():
        raise SystemExit(f"cargo did not produce {saddle_library}")
    versions = shell(args.repro, prefix,
                     "echo \"cc=$($CC --version | head -1)\"; echo \"cxx=$($CXX --version | head -1)\"; "
                     "echo \"fc=$($FC --version | head -1)\"; echo \"meson=$(meson --version)\"; "
                     "echo \"ninja=$(ninja --version)\"; echo \"rustc=$(rustc --version 2>/dev/null || true)\"", worktree)
    record = {
        "name": name, "revision": source["revision"], "tree": source["tree"], "worktree": str(worktree),
        "build_dir": str(build_dir), "fixture": fixture, "saddle_library": str(saddle_library), "targets": all_targets, "skipped_targets": skipped,
        "tools": dict(line.split("=", 1) for line in versions.splitlines() if "=" in line),
        "meson_options": options, "wraps": wraps, "meson_fallbacks": fallbacks,
        "saddle_build": saddle_build, "environment": str(prefix),
        "environment_packages_sha256": package_digest(prefix),
        "built_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"build_dir": str(build_dir), "targets": len(all_targets)}))


if __name__ == "__main__":
    main()
