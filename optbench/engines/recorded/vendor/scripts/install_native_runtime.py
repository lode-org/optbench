#!/usr/bin/env python3
"""Install a checksummed native runtime and its matching source on a cluster."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import sysconfig
import tarfile


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=Path, required=True)
    parser.add_argument("--source-revision", required=True)
    for kind in ("source", "runtime", "rgpot"):
        parser.add_argument(f"--{kind}-archive", type=Path, required=kind != "rgpot")
        parser.add_argument(f"--{kind}-sha256", required=kind != "rgpot")
    args = parser.parse_args()
    if (args.rgpot_archive is None) != (args.rgpot_sha256 is None):
        parser.error("a separate rgpot archive requires its checksum")
    kinds = ("source", "runtime", "rgpot") if args.rgpot_archive else ("source", "runtime")
    archives = {}
    for kind in kinds:
        archive = getattr(args, f"{kind}_archive").resolve()
        expected = getattr(args, f"{kind}_sha256")
        actual = digest(archive)
        if actual != expected:
            raise ValueError(f"{kind} archive checksum mismatch: {actual}")
        archives[kind] = {"path": str(archive), "sha256": actual}
    source_provenance = None
    if not args.rgpot_archive:
        with tarfile.open(args.source_archive) as stream:
            source_provenance = json.load(stream.extractfile("source-provenance.json"))
            stream.getmember("subprojects/rgpot/meson.build")
        if source_provenance["source_revision"] != args.source_revision:
            raise ValueError("bundled source revision does not match requested source")
        if not source_provenance.get("subprojects", {}).get("subprojects/rgpot/"):
            raise ValueError("source archive does not identify its bundled rgpot revision")
    with tarfile.open(args.runtime_archive) as stream:
        manifest = json.load(stream.extractfile("build-native/runtime.json"))
    if manifest["source_revision"] != args.source_revision:
        raise ValueError("runtime source revision does not match requested source")
    args.destination.mkdir(parents=True, exist_ok=False)
    for kind in ("source", "rgpot", "runtime"):
        if kind not in archives:
            continue
        target = args.destination
        if kind == "rgpot":
            target = target / "subprojects/rgpot"
            target.mkdir(parents=True, exist_ok=True)
        with tarfile.open(archives[kind]["path"]) as stream:
            stream.extractall(target, filter="data")
    build = args.destination / "build-native"
    for relative, record in manifest["files"].items():
        if digest(build / relative) != record["sha256"]:
            raise ValueError(f"runtime file checksum mismatch: {relative}")
    purelib = Path(sysconfig.get_paths()["purelib"])
    prefix = Path(sys.prefix)
    environment = os.environ.copy()
    environment.update(
        {
            "LD_LIBRARY_PATH": ":".join(
                map(str, (build / "lib", prefix / "lib", purelib / "torch/lib"))
            ),
            "OPAL_PREFIX": str(prefix),
            "CUDA_VISIBLE_DEVICES": "",
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
        }
    )
    reports = {}
    for relative in (
        "gprn",
        "gprd",
        "lib/librgsaddle.so",
        "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so",
    ):
        program = build / relative
        result = subprocess.run(
            ["ldd", str(program)],
            env=environment,
            capture_output=True,
            text=True,
            check=True,
        )
        reports[relative] = result.stdout + result.stderr
        if "not found" in reports[relative]:
            raise RuntimeError(f"missing runtime dependency: {relative}")
    for name in ("gprn", "gprd"):
        subprocess.run(
            [str(build / name), "--help"],
            env=environment,
            check=True,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.PIPE,
        )
    installation = {
        "source_revision": args.source_revision,
        "archives": archives,
        "source_provenance": source_provenance,
        "runtime_manifest_sha256": digest(build / "runtime.json"),
        "library_reports": reports,
        "prefix": str(prefix),
    }
    (args.destination / "installation.json").write_text(
        json.dumps(installation, indent=2) + "\n"
    )
    print(
        json.dumps(
            {
                "source": str(args.destination),
                "build": str(build),
                "files_verified": len(manifest["files"]),
            }
        )
    )


if __name__ == "__main__":
    main()
