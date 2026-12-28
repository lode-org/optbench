#!/usr/bin/env python3
"""Validate native campaign inputs and assign combined chemical environments."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

REPRO = Path(__file__).resolve().parents[3]
SOURCE = Path(os.environ.get("GPR_SOURCE_ROOT", REPRO.parent / "gpr_optim")).resolve()
sys.path.insert(0, str(SOURCE / "scripts"))


def main():
    from ase.io import read
    from gp_environment_types import environment_types, write_types_file

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=REPRO / "umaRuns/config/native_baker_birkholz.json")
    parser.add_argument("--data", type=Path, default=REPRO / "data")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    if sum(c["set"] == "baker" for c in manifest["cells"]) != 24 or sum(c["set"] == "birkholz" for c in manifest["cells"]) != 20:
        raise ValueError("campaign requires all 24 Baker and 20 Birkholz cases")
    summary = []
    for case in manifest["cells"]:
        model = args.data / case["model"]
        with model.open("rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != case["sha256"]:
                raise ValueError(f"model checksum differs: {case['label']}")
        frames = [read(args.data / case["endpoints"] / name) for name in ("reactant.con", "product.con")]
        reference = args.data / case["reference"]
        if not reference.is_file():
            raise FileNotFoundError(reference)
        labels, report = environment_types(frames, descriptor="knn+soap")
        output = args.data / case["environment_types"]
        output.parent.mkdir(parents=True, exist_ok=True)
        write_types_file(output, report)
        output.with_suffix(".json").write_text(json.dumps(report, indent=2) + "\n")
        row = {"set": case["set"], "label": case["label"], "environments": len(set(labels)),
               "base_types": len(report["base_roles"]), "reactive_atoms": report["reactive_atoms"]}
        summary.append(row)
        print(json.dumps(row), flush=True)
    (args.data / "environments/summary.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
