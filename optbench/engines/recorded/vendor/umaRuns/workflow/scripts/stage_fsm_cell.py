# /// script
# requires-python = ">=3.11"
# dependencies = ["readcon-chemfiles"]
# ///
"""Stage one FSM cell: rxn/{initial.xyz,final.xyz,chg,mult}.

The FSM driver reads its endpoints from a cell subdirectory rather than
from arguments, and mlfsm wants one multi-frame xyz with the reactant
as frame 0 and the product as frame 1: two single-frame files leave it
with a zero-length string and a node-growth loop that never terminates.

Conversion goes through readcon, which is what the con files were
written with, so the control reads the same geometries the methods do
rather than a second implementation's view of them.
"""

import argparse
import pathlib

import readcon as rc


def frames_to_xyz(frames, path: pathlib.Path) -> None:
    lines = []
    for frame in frames:
        lines.append(str(len(frame.atoms)))
        lines.append("")
        for a in frame.atoms:
            lines.append(f"{a.symbol} {a.x:.15f} {a.y:.15f} {a.z:.15f}")
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--reactant", type=pathlib.Path, required=True)
    ap.add_argument("--product", type=pathlib.Path, required=True)
    ap.add_argument("--cell", type=pathlib.Path, required=True)
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--mult", type=int, default=1)
    a = ap.parse_args()

    reactant = rc.read_first_frame(str(a.reactant))
    product = rc.read_first_frame(str(a.product))

    rxn = a.cell / "rxn"
    rxn.mkdir(parents=True, exist_ok=True)
    # initial.xyz carries both frames; final.xyz is the product alone,
    # which the driver reads for the product-side endpoint.
    frames_to_xyz([reactant, product], rxn / "initial.xyz")
    frames_to_xyz([product], rxn / "final.xyz")
    (rxn / "chg").write_text("%d\n" % a.charge)
    (rxn / "mult").write_text("%d\n" % a.mult)
    print(f"staged {rxn} ({len(reactant.atoms)} atoms)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
