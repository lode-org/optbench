#!/usr/bin/env python3
"""Freeze native executables and shared libraries for a benchmark campaign."""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tarfile


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def loaded_libraries(program: Path, env: dict[str, str]) -> dict[str, Path]:
    result = subprocess.run(
        ["ldd", str(program)], capture_output=True, text=True, env=env
    )
    report = result.stdout + result.stderr
    if result.returncode or "not found" in report:
        raise RuntimeError(f"{program}: {report}")
    return {
        name: Path(path)
        for name, path in re.findall(r"^\s*(\S+)\s+=>\s+(/\S+)", report, re.M)
    }


def retain_library(libraries: dict[str, Path], name: str, path: Path) -> None:
    """One runtime soname requires identical bytes across all loaded prefixes."""
    previous = libraries.get(name)
    if (previous is not None and previous.resolve() != path.resolve()
            and digest(previous) != digest(path)):
        raise ValueError(f"conflicting library {name}: {previous}, {path}")
    libraries.setdefault(name, path)


def prefix_runtime_providers(prefix: Path, *, include_gpu: bool = False
                             ) -> tuple[dict[Path, Path], dict[Path, Path]]:
    """Retain CPU transports and explicitly selected CUDA or ROCm providers."""
    modules: dict[Path, Path] = {}
    configurations: dict[Path, Path] = {}
    for relative, pattern, selected in (
        (Path("lib/ucx"), "*.so*", modules),
        (Path("lib/libibverbs"), "*.so*", modules),
        (Path("etc/libibverbs.d"), "*", configurations),
    ):
        for source in sorted((prefix / relative).glob(pattern)):
            if (relative == Path("lib/ucx") and not include_gpu
                    and re.search(r"_(cuda|rocm)(?:[_.]|$)", source.name)):
                continue
            if source.is_dir():
                continue
            if not source.is_file():
                raise FileNotFoundError(f"runtime provider is missing: {source}")
            if not source.resolve().is_relative_to(prefix):
                raise ValueError(f"runtime provider escapes its environment: {source}")
            selected[relative / source.name] = source
    return modules, configurations


def compiled_definitions(build: Path) -> set[str]:
    """Read the actual library compiler definitions recorded by Meson."""
    targets = json.loads((build / "meson-info/intro-targets.json").read_text())
    libraries = [target for target in targets
                 if target["name"] == "gpr_optim" and target["type"] == "shared library"]
    if len(libraries) != 1:
        raise ValueError("runtime requires one compiled gpr_optim shared-library target")
    return {argument[2:].split("=", 1)[0]
            for source in libraries[0]["target_sources"]
            if source.get("language") == "cpp"
            for argument in source["parameters"]
            if argument.startswith("-D")}


def driver_capabilities(help_text: str, definitions: set[str]) -> dict[str, bool]:
    """Combine CLI selection with the library's compiled dependencies."""
    return {
        "gp_manifold_chart": "--gp-manifold-chart" in help_text,
        "gp_geodesic_prior": "--gp-geodesic-prior" in help_text,
        "gp_geodesic_image_prior": "--gp-geodesic-image-prior" in help_text,
        "oracle_stencil": "--oracle-stencil " in help_text,
        "nonperiodic_gp": "--gp-nonperiodic" in help_text,
        "active_posterior": "--gp-active-posterior" in help_text,
        "seed_noise_policy": "--gp-seed-noise" in help_text,
        "dimer_rotation_projection": "--dimer-project-rotations" in help_text,
        "dimer_index_recovery": "--dimer-index-recovery" in help_text,
        "dimer_energy_floor": "--dimer-energy-floor" in help_text,
        "mmf_handoff_policy": "--mmf-handoff-policy" in help_text,
        "analytic_curvature": any(flag in help_text for flag in
                                  ("--dimer-analytic-curvature", "--gp-analytic-curvature")),
        "environment_residuals": (
            "--gp-environment-residuals" in help_text
            and {"GPR_USE_FEATOMIC", "USE_RGMIN"} <= definitions
        ),
        "pair_cutoff": "--gp-pair-cutoff" in help_text,
        "band_midpoint_certificate": "--band-midpoint-certificate" in help_text,
        "kappa_dimer": "--dimer-kappa-beta" in help_text,
        "kernel_threads": "--kernel-threads" in help_text and "GPR_USE_STDPAR" in definitions,
        "environment_gpu": "--environment-gpu-library" in help_text,
        "training_product_gpu": "--training-product-library" in help_text,
    }


def require_commit_id(revision: str) -> str:
    """A runtime is pinned to one commit, not to a directory nickname."""
    if not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError(
            "source_revision must be the full 40-character git commit"
        )
    return revision


def checkout_commit(source: Path, archive: Path | None = None) -> str:
    """Verify a clean checkout or all source members of a supplied Git archive."""
    if archive is not None:
        from stage_native_source import verify
        with tarfile.open(archive, "r:gz") as bundle:
            revision = require_commit_id(bundle.pax_headers.get("comment", ""))
        if verify(archive, source) == 0:
            raise ValueError("campaign source archive contains no files")
        return revision
    probe = subprocess.run(
        ["git", "-C", str(source), "rev-parse", "--is-inside-work-tree"],
        capture_output=True, text=True,
    )
    if probe.returncode != 0 or probe.stdout.strip() != "true":
        raise ValueError(f"campaign source is not a git checkout: {source}")
    dirty = subprocess.check_output(
        ["git", "-C", str(source), "status", "--porcelain",
         "--untracked-files=no"],
        text=True,
    ).strip()
    if dirty:
        raise ValueError(
            f"campaign source has uncommitted tracked changes: {source}"
        )
    return subprocess.check_output(
        ["git", "-C", str(source), "rev-parse", "HEAD"], text=True
    ).strip()


class RuntimeInputsChanged(ValueError):
    """A valid package belongs to another set of build inputs."""


def reuse_runtime(destination: Path, revision: str, programs: dict[Path, Path],
                  definitions: set[str], prefix: Path,
                  external: dict[str, Path]) -> dict:
    """Verify a complete package against every input of the requested build."""
    from runtime_cli import verify_runtime

    archive = destination.with_name(destination.name + ".tar.gz")
    manifest_path = destination / "runtime.json"
    if not manifest_path.is_file() or not archive.is_file():
        raise ValueError(f"runtime {destination} already exists but is incomplete")
    manifest = json.loads(manifest_path.read_text())
    expected = {str(relative): source for relative, source in programs.items()}
    if manifest.get("source_revision") != revision:
        raise RuntimeInputsChanged("existing runtime has a different source revision")
    if manifest.get("environment") != str(prefix):
        raise RuntimeInputsChanged("existing runtime has a different environment")
    if set(manifest.get("compiled_definitions", [])) != definitions:
        raise RuntimeInputsChanged("existing runtime has different compiler definitions")
    if manifest.get("external_libraries") != {k: str(v) for k, v in external.items()}:
        raise RuntimeInputsChanged("existing runtime has different external libraries")
    records = manifest["files"]
    if set(records) != set(expected):
        raise RuntimeInputsChanged("existing runtime has a different input file set")
    changed = [name for name, source in expected.items()
               if not source.is_file() or digest(source) != records[name].get("source_sha256")]
    if changed:
        raise RuntimeInputsChanged("existing runtime has different build inputs: " + ", ".join(sorted(changed)))
    archive_hash = digest(archive)
    verify_runtime(destination, prefix, archive_hash)
    return {"runtime": str(destination), "archive": str(archive),
            "archive_sha256": archive_hash, "files": len(records)}


def select_runtime(destination: Path, revision: str, programs: dict[Path, Path],
                   definitions: set[str], prefix: Path,
                   external: dict[str, Path]) -> tuple[Path, dict | None]:
    """Reuse matching bytes or choose a distinct name for a different build."""
    from runtime_cli import verify_runtime

    archive = destination.with_name(destination.name + ".tar.gz")
    if not destination.exists() and not archive.exists():
        return destination, None
    try:
        return destination, reuse_runtime(destination, revision, programs,
                                           definitions, prefix, external)
    except RuntimeInputsChanged:
        # A different build cannot conceal damage to an existing package.
        verify_runtime(destination, prefix, digest(archive))
    identity = {"revision": revision, "definitions": sorted(definitions),
                "environment": str(prefix),
                "external": {name: str(path) for name, path in external.items()},
                "files": {str(name): digest(path) for name, path in programs.items()}}
    fingerprint = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    selected = destination.with_name(f"{destination.name}-{fingerprint[:16]}")
    if not selected.exists() and not selected.with_name(selected.name + ".tar.gz").exists():
        return selected, None
    return selected, reuse_runtime(selected, revision, programs, definitions, prefix, external)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--saddle-library", required=True, type=Path)
    parser.add_argument("--destination", required=True, type=Path)
    parser.add_argument("--environment-gpu-library", type=Path,
                        help="include the stdpar environment kernel and its runtime dependencies")
    parser.add_argument("--predict-product-library", type=Path,
                        help="include the kernel_float prediction product library")
    parser.add_argument("--training-product-library", type=Path,
                        help="include the Scheme II training GEMM library")
    parser.add_argument("--include-gpu-transports", action="store_true",
                        help="include UCX CUDA and ROCm modules and verify their dependencies")
    parser.add_argument("--include-potserv", action="store_true",
                        help="include the native RPC server at subprojects/rgpot/CppCore/potserv")
    parser.add_argument("--source-revision", required=True)
    parser.add_argument("--reuse", action="store_true",
                        help="reuse matching inputs or preserve a distinct package for another build")
    parser.add_argument("--glibc-max", default="2.28")
    parser.add_argument(
        "--test-executables",
        nargs="*",
        type=Path,
        default=[],
        help="test executable paths relative to the build directory",
    )
    args = parser.parse_args()
    args.source_revision = require_commit_id(args.source_revision)
    build = args.build.resolve()
    destination = args.destination.resolve()
    engine = Path("subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so")
    programs = {
        Path("gprn"): build / "gprn",
        Path("gprd"): build / "gprd",
        engine: build / engine,
        Path("lib/librgsaddle.so"): args.saddle_library.resolve(),
    }
    if args.include_potserv:
        potserv = Path("subprojects/rgpot/CppCore/potserv")
        programs[potserv] = build / potserv
    if args.predict_product_library is not None:
        programs[Path("lib/libscheme_ii_product.so")] = args.predict_product_library.resolve()
    if args.training_product_library is not None:
        programs[Path("lib/libgpr_training_product.so")] = args.training_product_library.resolve()
    if args.environment_gpu_library is not None:
        programs[Path("lib/libgpr_stdpar_environment.so")] = args.environment_gpu_library.resolve()
    for relative in args.test_executables:
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError(
                f"test executable must be relative to the build: {relative}"
            )
        programs[relative] = build / relative
    prefix = Path(os.environ["CONDA_PREFIX"]).resolve()
    modules, configurations = prefix_runtime_providers(prefix, include_gpu=args.include_gpu_transports)
    programs.update(modules)
    verification_programs = tuple(programs)
    env = os.environ.copy()
    libraries: dict[str, Path] = {}
    external: dict[str, Path] = {}
    for source in programs.values():
        if not source.is_file():
            raise FileNotFoundError(f"runtime input is missing: {source}")
        for name, path in loaded_libraries(source, env).items():
            # External: the Torch runtime the installer resolves from its
            # own environment, and the host's system libraries. Everything
            # else (the build, the environment, the source tree's vendored
            # libraries, the descriptor venv) travels with the runtime.
            resolved = path.resolve()
            system = any(
                resolved.is_relative_to(root)
                for root in (Path("/lib"), Path("/lib64"), Path("/usr"))
            )
            if "/site-packages/torch/lib/" in str(path) or system:
                external[name] = path
                continue
            retain_library(libraries, name, path)
    for name, path in libraries.items():
        programs[Path("lib") / name] = path
    programs.update(configurations)
    if args.reuse:
        destination, reused = select_runtime(destination, args.source_revision, programs,
                                             compiled_definitions(build), prefix, external)
        if reused is not None:
            print(json.dumps(reused))
            return
    destination.mkdir(parents=True, exist_ok=False)
    records = {}
    allowed = tuple(int(part) for part in args.glibc_max.split("."))
    for relative, source in programs.items():
        target = destination / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source.resolve(), target)
        maximum = (0,)
        if relative not in configurations:
            rpath = "$ORIGIN/" + os.path.relpath(destination / "lib", target.parent)
            subprocess.run(["patchelf", "--set-rpath", rpath, str(target)], check=True)
            report = subprocess.check_output(
                ["readelf", "--version-info", str(target)], text=True
            )
            versions = {
                tuple(int(part) for part in version.split("."))
                for version in re.findall(r"Name: GLIBC_(\d+(?:\.\d+)+)", report)
            }
            maximum = max(versions, default=(0,))
            if maximum > allowed:
                raise ValueError(
                    f"{relative} requires GLIBC_{'.'.join(map(str, maximum))}, exceeds {args.glibc_max}"
                )
        records[str(relative)] = {
            "sha256": digest(target),
            "source_sha256": digest(source),
            "source": str(source),
            "glibc_max": ".".join(map(str, maximum)),
        }
    torch_directories = sorted(
        {
            str(path.parent)
            for path in external.values()
            if "/site-packages/torch/lib/" in str(path)
        }
    )
    env["LD_LIBRARY_PATH"] = ":".join(
        [str(destination / "lib"), *torch_directories, env.get("LD_LIBRARY_PATH", "")]
    )
    from runtime_cli import provider_environment
    env = provider_environment(destination, prefix, env)
    for relative in verification_programs:
        resolved = loaded_libraries(destination / relative, env)
        for name in libraries:
            if (
                name in resolved
                and resolved[name].resolve() != (destination / "lib" / name).resolve()
            ):
                raise RuntimeError(
                    f"{relative} loads {name} outside its frozen runtime: {resolved[name]}"
                )
    definitions = compiled_definitions(build)
    capabilities = {}
    for name in ("gprn", "gprd"):
        help_output = subprocess.run(
            [str(destination / name), "--help"],
            env=env,
            check=True,
            capture_output=True,
            text=True,
        )
        capabilities[name] = driver_capabilities(help_output.stdout, definitions)
    saddle = ctypes.CDLL(str(destination / "lib/librgsaddle.so"))
    capabilities["rgsaddle"] = {
        "kappa_dimer": hasattr(saddle, "rgsaddle_kappa_dimer_force"),
        # ABI minor 22: the ODE12r band method and the per-image Exp metric.
        "band_exp_precon": hasattr(saddle, "rgsaddle_band_set_exp_precon"),
    }
    manifest = {
        "source_revision": args.source_revision,
        "environment": str(prefix),
        "files": records,
        "capabilities": capabilities,
        "compiled_definitions": sorted(definitions),
        "external_libraries": {k: str(v) for k, v in external.items()},
    }
    (destination / "runtime.json").write_text(json.dumps(manifest, indent=2) + "\n")
    archive = destination.with_name(destination.name + ".tar.gz")
    partial = archive.with_name(archive.name + ".partial")
    with tarfile.open(partial, "w:gz") as stream:
        stream.add(destination, arcname="build-native")
    partial.replace(archive)
    print(
        json.dumps(
            {
                "runtime": str(destination),
                "archive": str(archive),
                "archive_sha256": digest(archive),
                "files": len(records),
            }
        )
    )


if __name__ == "__main__":
    main()
