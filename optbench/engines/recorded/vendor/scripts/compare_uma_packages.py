#!/usr/bin/env python3
"""Compare frozen and rebuilt UMA packages at retained molecular geometries."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import sys


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--exporter", type=Path, required=True)
    p.add_argument("--original", type=Path, required=True)
    p.add_argument("--rebuilt", type=Path, required=True)
    p.add_argument("--geometry", type=Path, action="append", required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--box", type=float, required=True)
    args = p.parse_args()
    spec = importlib.util.spec_from_file_location("uma_export", args.exporter)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    torch = module.torch
    original, rebuilt = module.load_aoti(args.original), module.load_aoti(args.rebuilt)
    def digest(path):
        with path.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()
    record = {"original_sha256": digest(args.original),
              "rebuilt_sha256": digest(args.rebuilt), "geometries": []}
    for geometry in args.geometry:
        atoms = module.load_atoms(str(geometry))
        positions = atoms.get_positions()
        atoms.set_positions(positions - positions.mean(axis=0) + args.box / 2)
        atoms.set_cell([args.box] * 3)
        atoms.set_pbc(True)
        atoms.info.update(charge=0, spin=1)
        inputs = module.pack_example(atoms, 0.4 * args.box, torch.device("cpu"),
                                     torch.float32, 100000)
        e0, f0 = module.run_aoti(original, inputs)
        e1, f1 = module.run_aoti(rebuilt, inputs)
        de = float(torch.max(torch.abs(e1 - e0)))
        df = float(torch.max(torch.abs(f1 - f0)))
        record["geometries"].append({"path": str(geometry), "sha256": digest(geometry),
              "energy_abs_error_ev": de, "force_max_abs_error_ev_per_angstrom": df,
              "passed": de < 1e-4 and df < 1e-4})
    record["passed"] = all(row["passed"] for row in record["geometries"])
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    return 0 if record["passed"] else 3


if __name__ == "__main__":
    raise SystemExit(main())
