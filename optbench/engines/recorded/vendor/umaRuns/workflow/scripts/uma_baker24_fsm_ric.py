#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "ase",
#     "numpy",
#     "mlfsm",
#     "fairchem-core",
#     "rgpycrumbs",
#     "torch",
# ]
# ///
"""FSM-RIC + ASE dimer baseline for one Baker cell on UMA omol.

Reconstruction of the terra campaign driver whose only copy lived in
/tmp. Settings follow the recorded ``summary.json`` blocks of the
uma-baker24-fsm-ric campaign: mlfsm FreezingString with RIC
interpolation, Cartesian optimizer, L-BFGS-B, maxiter 2, maxls 3,
dmax 0.3 A, 18 minimum nodes, then an ASE dimer (order 1) transition
state refine to the campaign force tolerance. Every calculator
invocation is counted through a wrapping calculator so the reported
totals are PES calls, not optimizer iterations.

The cell directory must hold ``rxn/{initial.xyz,final.xyz,chg,mult}``
(mlfsm convention). Charge and multiplicity come from those files;
``--mult`` overrides the file and is validated against electron
parity via rgpycrumbs when available.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np


def counting_calculator(base):
    """Wrap an ASE calculator; count each real calculate() call."""
    from ase.calculators.calculator import Calculator, all_changes

    class Counting(Calculator):
        implemented_properties = list(base.implemented_properties)

        def __init__(self):
            super().__init__()
            self.n_calls = 0

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            self.n_calls += 1
            base.calculate(atoms, properties, system_changes)
            self.results = dict(base.results)

    return Counting()



def bind_fixed_roll() -> None:
    """Make the UMA calculator reproducible run to run.

    fairchem-core 2.22.0 draws the roll of every edge frame from
    torch.rand at inference, in init_edge_rot_euler_angles and in
    axis_angle_wigner_hybrid. The network is equivariant in that roll, so
    a fixed roll is an equally valid gauge, and the outputs then agree
    bitwise between processes instead of at float32 rounding. This is the
    same binding the AOTI exporter applies before torch.export.
    """
    import torch
    import fairchem.core.models.uma.common.rotation as rot
    import fairchem.core.models.uma.escn_md as escn_md
    import fairchem.core.models.uma.common.quaternion.wigner_d_hybrid as wdh

    def _euler_angles_fixed_roll(edge_distance_vec):
        xyz = torch.nn.functional.normalize(edge_distance_vec).clamp(-1.0, 1.0)
        x, y, z = torch.split(xyz, 1, dim=1)
        beta = rot.Safeacos.apply(y.squeeze(-1))
        alpha = rot.Safeatan2.apply(x.squeeze(-1), z.squeeze(-1))
        gamma = torch.zeros_like(alpha)
        return -gamma, -beta, -alpha

    class _FixedRollTorch:
        def __getattr__(self, name):
            return getattr(torch, name)

        def rand(self, *shape, **kwargs):
            return torch.zeros(*shape, **kwargs)

    rot.init_edge_rot_euler_angles = _euler_angles_fixed_roll
    escn_md.init_edge_rot_euler_angles = _euler_angles_fixed_roll
    wdh.torch = _FixedRollTorch()

def seeded_displacement(shape, seed: int):
    """Gaussian start displacement for the dimer, 0.1 A per component, from ``seed``."""
    return np.random.default_rng(seed).normal(0.0, 0.1, size=shape)


def uma_calculator(model: str, task_name: str):
    import torch
    from fairchem.core import FAIRChemCalculator, pretrained_mlip

    dev = "cuda" if torch.cuda.is_available() else "cpu"
    predictor = pretrained_mlip.get_predict_unit(model, device=dev)
    bind_fixed_roll()
    return FAIRChemCalculator(predictor, task_name=task_name)


def run_cell(
    cell_dir: Path,
    *,
    model: str = "uma-s-1p1",
    task_name: str = "omol",
    nnodes_min: int = 18,
    maxiter: int = 2,
    maxls: int = 3,
    dmax: float = 0.3,
    method: str = "L-BFGS-B",
    fmax: float = 0.0514221,
    mult_override: int | None = None,
    dimer_max_steps: int = 2000,
    seed: int | None = None,
    validator_root: Path | None = None,
    threads: int = 1,
    box: float = 25.0,
) -> dict:
    from mlfsm.cos import FreezingString
    from mlfsm.opt import CartesianOptimizer
    from mlfsm.utils import load_xyz

    rxn = cell_dir / "rxn"
    reactant, product = load_xyz(rxn)
    chg = int((rxn / "chg").read_text())
    mult = int((rxn / "mult").read_text())
    if mult_override is not None:
        # Explicit override skips parity validation: it is the knob for
        # deliberately reproducing a historical wrong-spin run.
        mult = int(mult_override)
    else:
        try:
            from rgpycrumbs.uma import validate_spin

            validate_spin(reactant.get_atomic_numbers(), charge=chg, spin=mult)
        except ImportError:
            pass

    for atoms in (reactant, product):
        atoms.info.update({"charge": chg, "spin": mult})
        chg_list = atoms.get_initial_charges()
        chg_list[0] = chg
        mm = atoms.get_initial_magnetic_moments()
        mm[0] = mult - 1
        atoms.set_initial_charges(chg_list)
        atoms.set_initial_magnetic_moments(mm)

    from baseline_oracle import make_oracle

    base = make_oracle(model, task_name, chg, mult, threads=threads, box=box)
    fsm_calc = counting_calculator(base)

    t0 = time.monotonic()
    # mlfsm 1.0.1 takes no output argument; the six positional
    # settings are unchanged from the recorded campaign.
    string = FreezingString(reactant, product, nnodes_min, "ric", 100, 0.0)
    optimizer = CartesianOptimizer(fsm_calc, method, maxiter, maxls, dmax)
    while string.growing:
        string.grow()
        string.optimize(optimizer)
    fsm_secs = time.monotonic() - t0

    # Final string is the reactant-side nodes plus the product side
    # reversed. Optimized nodes carry stored energies; only the frozen
    # endpoints are None and cost the two extra evaluations the
    # recorded campaigns show (fsm_wrapper_calls = ngrad + 2).
    nodes = list(string.r_string) + list(reversed(string.p_string))
    stored = list(string.r_energy) + list(reversed(string.p_energy))
    energies = []
    for img, e in zip(nodes, stored):
        if e is None:
            probe = img.copy()
            probe.info.update({"charge": chg, "spin": mult})
            probe.calc = fsm_calc
            e = float(probe.get_potential_energy())
        energies.append(float(e))
    peak = int(np.argmax(energies))
    guess = nodes[peak].copy()
    guess.info.update({"charge": chg, "spin": mult})

    from ase.mep.dimer import DimerControl, MinModeAtoms, MinModeTranslate
    from ase.parallel import world

    ts_calc = counting_calculator(base)
    guess.calc = ts_calc
    control = DimerControl(
        logfile=str(cell_dir / "dimer.log"),
        eigenmode_logfile=None,
        comm=world,
        eigenmode_method="dimer",
        f_rot_min=0.1,
        f_rot_max=1.00,
        max_num_rot=1,
        trial_angle=3.141592653589793 / 4.0,
        trial_trans_step=0.001,
        maximum_translation=0.1,
        cg_translation=True,
        use_central_forces=True,
        dimer_separation=0.0001,
        initial_eigenmode_method="displacement",
        extrapolate_forces=False,
        displacement_method="gauss" if seed is None else "vector",
        gauss_std=0.1,
        order=1,
        mask=None,
        displacement_center=None,
        displacement_radius=None,
        number_of_displacement_atoms=None,
    )
    mma = MinModeAtoms(guess, control, eigenmodes=None, random_seed=None, comm=world)
    if seed is None:
        # The displacement comes from numpy's global generator.
        mma.displace(
            displacement_vector=None, mask=None, method=None,
            displacement_center=None, radius=None, number_of_atoms=None,
            gauss_std=None, mic=True, log=True,
        )
    else:
        # The same Gaussian displacement, 0.1 A per component,
        # from a generator owned by the seed.
        mma.displace(
            displacement_vector=seeded_displacement(guess.positions.shape, seed),
            mask=None, method=None, displacement_center=None, radius=None,
            number_of_atoms=None, gauss_std=None, mic=True, log=True,
        )
    t1 = time.monotonic()
    opt = MinModeTranslate(mma, logfile=str(cell_dir / "dimer_opt.log"), trajectory=None)
    opt.run(fmax=fmax, steps=dimer_max_steps)
    ts_secs = time.monotonic() - t1

    forces = mma.get_forces()
    ts_fmax = float(np.sqrt((forces**2).sum(axis=1)).max())
    ts_energy = float(mma.get_potential_energy())

    # Endpoint energies were already evaluated for peak selection.
    e_reactant = energies[0]
    e_product = energies[-1]

    from ase.io import write as ase_write

    ase_write(cell_dir / "ts.xyz", mma.atoms)
    # The string's highest node, written so a single-ended method can start
    # from the same guess without repeating the string.
    ase_write(cell_dir / "fsm_guess.xyz", nodes[peak])

    validation = {}
    if validator_root is not None:
        from validate_baseline_saddle import validate

        final = mma.atoms.copy()
        final.info.update({"charge": chg, "spin": mult})
        validation = validate(final, counting_calculator(base), validator_root, fmax)

    from mlfsm import __version__ as mlfsm_version

    summary = {
        "label": cell_dir.name,
        "charge": chg,
        "spin": mult,
        "mlfsm_version": mlfsm_version,
        "fsm_string_ngrad": int(string.ngrad),
        "fsm_wrapper_calls": int(fsm_calc.n_calls),
        "ts_wrapper_calls": int(ts_calc.n_calls),
        "total_wrapper_calls": int(fsm_calc.n_calls + ts_calc.n_calls),
        "ts_converged": bool(ts_fmax <= fmax),
        "ts_fmax_eV_A": ts_fmax,
        "fmax_tol_eV_A": fmax,
        "fsm_guess_energy_eV": float(energies[peak]),
        "ts_energy_eV": ts_energy,
        "reactant_energy_eV": e_reactant,
        "product_energy_eV": e_product,
        "forward_barrier_eV": ts_energy - e_reactant,
        "reverse_barrier_eV": ts_energy - e_product,
        "n_nodes": len(nodes),
        "seed": seed,
        **validation,
        "fsm_secs": fsm_secs,
        "ts_secs": ts_secs,
        "settings": {
            "interp": "ric",
            "optcoords": "cart",
            "N_nodes": nnodes_min,
            "N_opt": maxiter,
            "N_ls": maxls,
            "dmax_A": dmax,
            "method": method,
            "ts": "ase_dimer_order_1",
            "calculator": model,
            "oracle_threads": threads,
            "task_name": task_name,
        },
    }
    (cell_dir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cell_dir", type=Path)
    p.add_argument("--model", default="uma-s-1p1")
    p.add_argument("--task", default="omol")
    p.add_argument("--fmax", type=float, default=0.0514221)
    p.add_argument("--mult", type=int, default=None, help="Override rxn/mult.")
    p.add_argument("--seed", type=int, default=None,
                   help="Seed of the dimer's initial displacement; omitted, ASE's "
                        "global numpy generator is used and the run is not reproducible.")
    p.add_argument("--threads", type=int, default=1,
                   help="torch intra-op threads for the oracle (rgpot package)")
    p.add_argument("--box", type=float, default=25.0,
                   help="cubic molecular box the package was traced in")
    p.add_argument("--validator-root", type=Path, default=None,
                   help="gpr_optim source tree whose scripts/validate_saddle.py "
                        "certifies the final geometry; calls are reported apart.")
    args = p.parse_args()
    summary = run_cell(
        args.cell_dir,
        model=args.model,
        task_name=args.task,
        fmax=args.fmax,
        mult_override=args.mult,
        seed=args.seed,
        validator_root=args.validator_root,
        threads=args.threads,
        box=args.box,
    )
    print(json.dumps(summary, indent=2))
    return 0 if summary["ts_converged"] else 1


if __name__ == "__main__":
    sys.exit(main())
