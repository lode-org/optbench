#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["readcon-chemfiles==0.17.1"]
# ///
"""Write new positions into a copy of a CON template through readcon.

usage: con_positions.py TEMPLATE DESTINATION < positions.json

The positions arrive on stdin as a JSON list of [x, y, z] rows in the
template's atom order. Species, atom ids, fixed flags, masses, cell and
headers come from the template. Thirty decimals keep every coordinate
with magnitude above 1e-13 A exact on the way back in.
"""
from __future__ import annotations

import json
import sys

import readcon as rc

PRECISION = 30


def write_positions(template, positions, destination):
    frame = rc.read_first_frame(str(template))
    atoms = frame.atoms
    if len(atoms) != len(positions):
        raise ValueError(
            f"CON template has {len(atoms)} atoms, geometry has {len(positions)}"
        )
    for atom, (x, y, z) in zip(atoms, positions):
        atom.x, atom.y, atom.z = float(x), float(y), float(z)
    rc.write_con(str(destination), [frame], precision=PRECISION)


def main() -> int:
    template, destination = sys.argv[1], sys.argv[2]
    try:
        write_positions(template, json.load(sys.stdin), destination)
    except ValueError as error:
        print(error, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
