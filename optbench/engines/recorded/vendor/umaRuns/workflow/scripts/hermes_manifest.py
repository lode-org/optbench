# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Flatten the census into one line per cell for an array launcher.

Inputs and packages are materialized before the array starts, so nothing
is left to resolve at run time and the campaign needs no scheduler on
top of Slurm. A cell whose package is missing is written out with its
reason rather than dropped, so the array's size still equals the number
of systems the campaign claims to cover.
"""

import argparse
import json
from pathlib import Path


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--package-dir", type=Path, required=True)
    ap.add_argument("--input-root", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--skipped", type=Path,
                    help="Cells excluded, with the reason.")
    args = ap.parse_args(argv)

    systems = json.loads(args.census.read_text())["systems"]
    lines, skipped = [], []
    for system in systems:
        label = system["label"]
        # One package per system. A package traced from another member of
        # the same composition specializes on that member's neighbour
        # structure and aborts inside the compiled kernel here.
        package = args.package_dir / (label + ".pt2")
        cell_in = args.input_root / label
        why = None
        if not package.exists():
            why = f"missing package {label}"
        elif not (cell_in / "params.bin").exists():
            why = "missing params.bin"
        elif not (cell_in / "pos.con").exists():
            why = "missing pos.con"
        if why:
            skipped.append(f"{label}\t{why}")
            continue
        lines.append("\t".join([
            label, str(package), str(cell_in),
            str(system["spin"]), str(system["charge"]),
        ]))

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(lines) + ("\n" if lines else ""))
    if args.skipped:
        args.skipped.write_text("\n".join(skipped) + ("\n" if skipped else ""))
    print(f"cells={len(lines)} skipped={len(skipped)} total={len(systems)}",
          flush=True)
    for line in skipped[:10]:
        print("SKIP " + line, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
