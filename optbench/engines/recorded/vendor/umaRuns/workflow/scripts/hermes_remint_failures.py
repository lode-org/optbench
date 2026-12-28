# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Re-mint the cells that aborted inside the compiled model, at a wider box.

A package is valid only while the traced neighbour graph still describes
the geometry, and --molecular-box buys that by making the graph complete
out to 0.4*L. A molecule that stays inside that radius is safe for the
whole search; one that stretches past it during the search is not, and
it aborts with an index past the atom count raised from inside the AOTI
kernel. Measured rate at L=25: about 1.5% of cells.

The cure is a wider box for those cells specifically. Re-minting the
whole set would slow every cell to fix a few, because the complete
graph costs O(N^2).

A cell is selected only when its recorded failure carries the abort
signature. A search that genuinely failed to converge is left alone --
re-minting it would be changing the method until the answer improves,
which is a different thing entirely.
"""

import argparse
import json
import subprocess
from pathlib import Path

# The compiled-kernel abort: an index past the atom count, surfaced
# through the AOTI runner. Distinct from a saddle search that ran and
# did not converge.
ABORT_MARKERS = ("exit -6", "index out of bounds", "run_func_")


def failed_cells(cells_root: Path):
    out = []
    for result in sorted(cells_root.glob("*/*/result.json")):
        if "." in result.parent.parent.name:
            continue
        record = json.loads(result.read_text())
        if record.get("converged"):
            continue
        reason = str(record.get("reason", ""))
        if any(marker in reason for marker in ABORT_MARKERS):
            out.append((record.get("label") or result.parent.name, result))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cells-root", type=Path, required=True)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--geom-dir", type=Path, required=True,
                    help="Scratch xyz written by the mint.")
    ap.add_argument("--exporter", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--python", default="python3")
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="omol")
    ap.add_argument("--molecular-box", type=float, default=40.0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args(argv)

    systems = {s["label"]: s
               for s in json.loads(args.census.read_text())["systems"]}
    targets = failed_cells(args.cells_root)
    print(f"aborted cells: {len(targets)}", flush=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    minted, failed = 0, []
    for label, result_path in targets:
        system = systems.get(label)
        if system is None:
            failed.append((label, "not in census"))
            continue
        out = args.out_dir / f"{label}.pt2"
        print(f"REMINT {label} box={args.molecular_box}", flush=True)
        if args.dry_run:
            continue
        if out.exists():
            minted += 1
            continue
        cmd = [
            args.python, str(args.exporter),
            "--model", args.model,
            "--atoms", str(args.geom_dir / f"{label}.xyz"),
            "--charge", str(system["charge"]),
            "--spin", str(system["spin"]),
            "--task", args.task,
            "--label", label,
            "--out", str(out),
            "--molecular-box", repr(args.molecular_box),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode == 0 and out.exists():
            minted += 1
            # Drop the recorded failure so the farm reruns this cell
            # against the new package on its next pass.
            result_path.unlink()
        else:
            tail = (proc.stderr or proc.stdout or "").strip().splitlines()
            failed.append((label, tail[-1][:160] if tail else "no output"))
            print(f"FAIL {label}: {failed[-1][1]}", flush=True)

    print(f"DONE reminted={minted} failed={len(failed)}", flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
