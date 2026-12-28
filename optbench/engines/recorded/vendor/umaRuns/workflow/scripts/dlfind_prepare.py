#!/usr/bin/env -S uv run --script
# SPDX-License-Identifier: MIT
# /// script
# requires-python = ">=3.11"
# dependencies = ["ase>=3.23", "readcon-chemfiles", "numpy"]
# ///
"""Write DL-FIND xyz inputs from readcon frames.

midpoint writes the IDPP image at n_images//2. That guess does not use
a reference saddle. pair writes reactant.xyz and product.xyz for GPR-MEP.
"""
from __future__ import annotations

import argparse
from pathlib import Path

from public_gp_runtime import bind_charge_spin, read_con


def write_xyz(path: Path, atoms) -> None:
    lines = [str(len(atoms)), path.name]
    for symbol, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.positions):
        lines.append(f"{symbol} {x:.10f} {y:.10f} {z:.10f}")
    path.write_text("\n".join(lines) + "\n")


def idpp_midpoint(start, end, n_images: int):
    from ase.mep import NEB

    images = [start] + [start.copy() for _ in range(n_images - 2)] + [end]
    for image in images:
        image.info.update(start.info)
    neb = NEB(images, k=0.1, climb=False, parallel=False, method="aseneb", remove_rotation_and_translation=False, world=None, allow_shared_calculator=False, precon=None)
    neb.interpolate(method="idpp", mic=False, apply_constraint=None)
    return images[n_images // 2]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--mode", choices=("copy", "midpoint", "pair", "masses"), required=True)
    parser.add_argument("--reactant", type=Path, required=True)
    parser.add_argument("--product", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--out-dir", type=Path)
    parser.add_argument("--n-images", type=int, default=8)
    parser.add_argument("--charge", type=int, default=0)
    parser.add_argument("--spin", type=int, default=1)
    args = parser.parse_args()
    if args.mode == "masses":
        from ase.data import atomic_masses, atomic_numbers
        from ase.io import read

        atoms = read(args.reactant)
        print(" ".join(f"{atomic_masses[atomic_numbers[s]]:.8f}" for s in atoms.get_chemical_symbols()))
        return 0
    start = read_con(args.reactant)
    bind_charge_spin(start, args.charge, args.spin)
    if args.mode == "copy":
        if args.out is None:
            raise SystemExit("--out is required")
        write_xyz(args.out, start)
        return 0
    if args.product is None:
        raise SystemExit("--product is required")
    end = read_con(args.product)
    bind_charge_spin(end, args.charge, args.spin)
    if args.mode == "pair":
        if args.out_dir is None:
            raise SystemExit("--out-dir is required")
        args.out_dir.mkdir(parents=True, exist_ok=True)
        write_xyz(args.out_dir / "reactant.xyz", start)
        write_xyz(args.out_dir / "product.xyz", end)
        return 0
    if args.out is None:
        raise SystemExit("--out is required")
    write_xyz(args.out, idpp_midpoint(start, end, args.n_images))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
