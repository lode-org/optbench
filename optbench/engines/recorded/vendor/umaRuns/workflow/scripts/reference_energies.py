# /// script
# requires-python = ">=3.11"
# dependencies = ["ase", "numpy", "fairchem-core", "torch"]
# ///
"""Reference energies of a benchmark set on the universal potential.

For every label: the reactant and product endpoints (con files) and the
reference saddle (xyz) are evaluated with the FAIRChem UMA calculator, and
the barrier is the saddle energy minus the reactant energy. The calculator is
bound to a fixed roll gauge so the numbers are reproducible run to run (the
same binding the AOTI exporter applies), and charge and spin come from the
census when there is one, else from the label and the electron parity.

    uv run --script reference_energies.py --set baker24 \
        --endpoints ../data/baker/endpoints-irc \
        --saddles ../../gpr_optim/bench_data/baker/reference_saddles \
        --census ../data/baker/census.json \
        --out provenance/baker_reference_barriers.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def bind_fixed_roll() -> None:
    import torch
    import fairchem.core.models.uma.common.rotation as rot
    import fairchem.core.models.uma.escn_md as escn_md
    import fairchem.core.models.uma.common.quaternion.wigner_d_hybrid as wdh

    def _euler_angles_fixed_roll(edge_distance_vec):
        xyz = torch.nn.functional.normalize(edge_distance_vec).clamp(-1.0, 1.0)
        x, y, z = torch.split(xyz, 1, dim=1)
        beta = rot.Safeacos.apply(y.squeeze(-1))
        alpha = rot.Safeatan2.apply(x.squeeze(-1), z.squeeze(-1))
        return -torch.zeros_like(alpha), -beta, -alpha

    class _FixedRollTorch:
        def __getattr__(self, name):
            return getattr(torch, name)

        def rand(self, *shape, **kwargs):
            return torch.zeros(*shape, **kwargs)

    rot.init_edge_rot_euler_angles = _euler_angles_fixed_roll
    escn_md.init_edge_rot_euler_angles = _euler_angles_fixed_roll
    wdh.torch = _FixedRollTorch()


def charge_spin(label: str, atoms, census: dict) -> tuple[int, int]:
    row = census.get(label)
    if row is not None and "charge" in row and "spin" in row:
        return int(row["charge"]), int(row["spin"])
    charge = -1 if "anion" in label else (1 if "cation" in label else 0)
    if row is not None and "charge" in row:
        charge = int(row["charge"])
    electrons = int(atoms.get_atomic_numbers().sum()) - charge
    return charge, (2 if electrons % 2 else 1)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", required=True)
    ap.add_argument("--endpoints", required=True, help="dir with <label>/reactant.con and product.con")
    ap.add_argument("--saddles", required=True, help="dir with <label>.xyz reference saddles")
    ap.add_argument("--census", default=None)
    ap.add_argument("--labels", nargs="*", default=None)
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="omol")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    import torch
    from ase.io import read
    from fairchem.core import FAIRChemCalculator, pretrained_mlip

    torch.set_num_threads(1)
    bind_fixed_roll()
    predictor = pretrained_mlip.get_predict_unit(args.model, device="cpu")
    calc = FAIRChemCalculator(predictor, task_name=args.task)

    census = {}
    if args.census and Path(args.census).exists():
        census = {r["label"]: r for r in json.load(open(args.census)).get("systems", [])}
    saddles = Path(args.saddles)
    labels = args.labels or sorted(p.stem for p in saddles.glob("*.xyz"))
    out: dict[str, dict] = {}
    for label in labels:
        frames = {
            "reactant": read(Path(args.endpoints) / label / "reactant.con", format="eon"),
            "product": read(Path(args.endpoints) / label / "product.con", format="eon"),
            "ts": read(saddles / f"{label}.xyz"),
        }
        charge, spin = charge_spin(label, frames["ts"], census)
        energies = {}
        for name, atoms in frames.items():
            atoms.info["charge"] = charge
            atoms.info["spin"] = spin
            atoms.calc = calc
            energies[name] = float(atoms.get_potential_energy())
        out[label] = {
            "ts": round(energies["ts"], 6),
            "reactant": round(energies["reactant"], 6),
            "product": round(energies["product"], 6),
            "barrier": round(energies["ts"] - energies["reactant"], 6),
            "charge": charge,
            "spin": spin,
        }
        print(f"{label}: barrier {out[label]['barrier']:.4f} eV (q={charge}, 2S+1={spin})", flush=True)
    doc = {"set": args.set, "model": args.model, "task": args.task, "gauge": "fixed roll", "systems": out}
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    json.dump(doc, open(args.out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
