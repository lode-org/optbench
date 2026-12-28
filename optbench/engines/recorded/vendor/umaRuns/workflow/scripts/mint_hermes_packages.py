# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Mint one UMA AOTI package per distinct (formula, spin).

Reads the census, writes the representative geometry of each group to
a scratch xyz, and calls the rgpot exporter once per group. A package
already on disk is left alone, so an interrupted mint resumes.

The exporter needs a compiler named plainly on PATH; inductor invokes
`g++`, not the conda triplet name, so the caller is responsible for
supplying that shim.
"""

import argparse
import json
import subprocess
import zipfile
from pathlib import Path


def write_xyz(archive, member, out_path):
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(archive.read(member))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--hermes-zip", type=Path, required=True)
    ap.add_argument("--exporter", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--python", default="python3")
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="omol")
    ap.add_argument("--only", default=None,
                    help="Mint just this package name.")
    args = ap.parse_args(argv)

    census = json.loads(args.census.read_text())
    by_label = {s["label"]: s for s in census["systems"]}
    archive = zipfile.ZipFile(args.hermes_zip)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    scratch = args.out_dir / "_geom"

    packages = census["packages"]
    if args.only:
        packages = [p for p in packages if p["name"] == args.only]
        if not packages:
            raise SystemExit(f"no package named {args.only}")

    members = {}
    for system in census["systems"]:
        members.setdefault(system["package"], []).append(system)

    minted, skipped, failed = 0, 0, []
    for package in packages:
        out = args.out_dir / f"{package['name']}.pt2"
        if out.exists():
            skipped += 1
            continue
        # The trace fixes the composition, not the coordinates, so any
        # member of the group is a legitimate geometry to export from.
        # The exporter's parity gate compares its own neighbour list
        # against ASE, and a geometry with a pair sitting exactly on the
        # cutoff can straddle the two lists and fail on a group whose
        # other members export cleanly. Walk the group rather than
        # losing every cell in it to one unlucky representative.
        candidates = [package["representative"]]
        candidates += [
            s["label"] for s in members.get(package["name"], [])
            if s["label"] != package["representative"]
        ]
        geom = scratch / f"{package['name']}.xyz"
        last = "no candidate"
        for attempt, label in enumerate(candidates):
            write_xyz(archive, by_label[label]["source"], geom)
            cmd = [
                args.python, str(args.exporter),
                "--model", args.model,
                "--atoms", str(geom),
                "--charge", str(package["charge"]),
                "--spin", str(package["spin"]),
                "--task", args.task,
                "--label", package["name"],
                "--out", str(out),
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode == 0 and out.exists():
                minted += 1
                note = "" if attempt == 0 else f" (via {label})"
                print(f"MINTED {package['name']} -> {out}{note}", flush=True)
                break
            tail = (proc.stderr or proc.stdout or "").strip().splitlines()
            last = tail[-1][:200] if tail else "no output"
            print(f"RETRY {package['name']} on {label}: {last}", flush=True)
        else:
            failed.append((package["name"], last))
            print(f"FAIL {package['name']}: {last}", flush=True)

    print(f"minted={minted} skipped={skipped} failed={len(failed)}",
          flush=True)
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
