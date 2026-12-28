#!/usr/bin/env python3
"""Describe an installed GPRidge module as a native runtime for the case runner.

The case runner (umaRuns/workflow/scripts/run_native_case.py) takes a runtime
directory: the two drivers, the UMA engine, the saddle library and a
runtime.json that records their checksums and what the drivers can do. A
campaign build packages one by copying a build tree. An installed module
(EasyBuild through eb-local, say) is already a fixed installation that finds
its libraries through its own run paths, so this writes the same layout as
links into the module's prefix, and nothing is copied or relinked.

usage: module_runtime.py PREFIX --source-revision SHA --module NAME --destination DIR
"""
from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from package_native_runtime import driver_capabilities, require_commit_id  # noqa: E402

LAYOUT = {
    "gprn": "bin/gprn",
    "gprd": "bin/gprd",
    "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so": "lib/libuma_engine.so",
    "lib/librgsaddle.so": "lib/librgsaddle.so",
    # The runner's independent validation reads the observation archive.
    "lib/libreadcon_db.so": "lib/libreadcon_db.so",
}


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("prefix", type=Path)
    parser.add_argument("--source-revision", required=True)
    parser.add_argument("--module", required=True, help="the module name, for the record")
    parser.add_argument("--destination", type=Path, required=True)
    args = parser.parse_args()
    revision = require_commit_id(args.source_revision)
    prefix = args.prefix.resolve()
    destination = args.destination.resolve()
    destination.mkdir(parents=True, exist_ok=False)
    files = {}
    for relative, installed in LAYOUT.items():
        source = prefix / installed
        if not source.is_file():
            raise FileNotFoundError(f"the module has no {installed}: {source}")
        link = destination / relative
        link.parent.mkdir(parents=True, exist_ok=True)
        link.symlink_to(source)
        files[relative] = {"sha256": digest(source), "source": str(source)}
    # Without LD_LIBRARY_PATH: the programs must find every library through
    # their run paths, as they do when the module is loaded.
    env = {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"}
    capabilities = {}
    for name in ("gprn", "gprd"):
        help_text = subprocess.run([str(destination / name), "--help"], env=env,
                                   check=True, capture_output=True, text=True).stdout
        # A module records no compiler definitions, so the capabilities
        # that need one (environment residuals, kernel threads) are off.
        capabilities[name] = driver_capabilities(help_text, set())
    saddle = ctypes.CDLL(str(destination / "lib/librgsaddle.so"))
    capabilities["rgsaddle"] = {
        "kappa_dimer": hasattr(saddle, "rgsaddle_kappa_dimer_force"),
        "band_exp_precon": hasattr(saddle, "rgsaddle_band_set_exp_precon"),
    }
    manifest = {
        "source_revision": revision,
        "environment": f"module {args.module} at {prefix}",
        "files": files,
        "capabilities": capabilities,
        "compiled_definitions": [],
        "external_libraries": {},
    }
    (destination / "runtime.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps({"runtime": str(destination), "files": len(files),
                      "kappa_dimer": capabilities["rgsaddle"]["kappa_dimer"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
