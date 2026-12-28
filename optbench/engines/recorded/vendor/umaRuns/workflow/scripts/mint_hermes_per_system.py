# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Mint one AOTI package per system, traced on a fixed molecular box.

The box is what makes a package usable, and it took two wrong turns to
establish that. Cells abort inside the compiled kernel with "index out
of bounds: 0 <= tmp15 < N", N being the atom count. The first reading
blamed sharing one package across a composition group, because every
crashing cell was a non-representative member while each group's own
representative converged. Minting per system refuted it: a cell crashed
just the same against a package traced from its own geometry.

What actually matters is that the default export traces the neighbour
graph at the geometry it was given, under a 300-neighbour cap. A saddle
search moves the geometry, the neighbour list changes, and the traced
indices no longer describe it. Composition sharing only made that more
likely to bite early, which is why it looked like the cause.

--molecular-box switches the exporter to complete-graph tracing (cutoff
0.4*L, no neighbour cap). The model's own envelope zeroes pairs beyond
its cutoff, so the wider graph is exact and merely fixes the edge count,
leaving one package valid as the geometry moves. The box must match the
one the inputs were written in.

Cells are independent, so the mint farms across cores; a package already
on disk is left alone, so an interrupted mint resumes. Concurrent mints
get private inductor caches, since sharing those produced a separate,
intermittent version of the same abort.
"""

import argparse
import json
import os
import subprocess
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path


def mint_one(task):
    label, source, charge, spin, opts = task
    out = Path(opts["out_dir"]) / f"{label}.pt2"
    if out.exists():
        return label, "skip", ""
    geom = Path(opts["out_dir"]) / "_geom" / f"{label}.xyz"
    geom.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(opts["zip"]) as archive:
        geom.write_bytes(archive.read(source))
    # Inductor compiles into these; concurrent mints must not share them.
    env = dict(os.environ)
    scratch = Path(opts["out_dir"]) / "_scratch" / label
    scratch.mkdir(parents=True, exist_ok=True)
    env["TMPDIR"] = str(scratch)
    env["TORCHINDUCTOR_CACHE_DIR"] = str(scratch / "inductor")
    env["OMP_NUM_THREADS"] = "1"
    cmd = [
        opts["python"], opts["exporter"],
        "--model", opts["model"],
        "--atoms", str(geom),
        "--charge", str(charge),
        "--spin", str(spin),
        "--task", opts["task"],
        "--label", label,
        "--out", str(out),
    ]
    # Without a box the graph is traced at the starting geometry under a
    # 300-neighbour cap, and the first search step that changes the
    # neighbour list aborts inside the compiled kernel with an index past
    # the atom count. The box switches the exporter to complete-graph
    # tracing (cutoff 0.4*L, no neighbour cap), which the model's own
    # envelope makes exact, so one package stays valid as the geometry
    # moves. Match the box the inputs were written in.
    if opts["molecular_box"] > 0.0:
        cmd += ["--molecular-box", repr(opts["molecular_box"])]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if proc.returncode == 0 and out.exists():
        return label, "minted", ""
    tail = (proc.stderr or proc.stdout or "").strip().splitlines()
    return label, "failed", tail[-1][:160] if tail else "no output"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--census", type=Path, required=True)
    ap.add_argument("--hermes-zip", type=Path, required=True)
    ap.add_argument("--exporter", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--python", default="python3")
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="omol")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--molecular-box", type=float, default=25.0,
                    help="Box edge in Angstrom; must match the box the "
                         "inputs were written in. Zero disables.")
    args = ap.parse_args(argv)

    systems = json.loads(args.census.read_text())["systems"]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    opts = {
        "out_dir": str(args.out_dir), "zip": str(args.hermes_zip),
        "python": args.python, "exporter": str(args.exporter),
        "model": args.model, "task": args.task,
        "molecular_box": float(args.molecular_box),
    }
    tasks = [(s["label"], s["source"], s["charge"], s["spin"], opts)
             for s in systems]

    counts = {"minted": 0, "skip": 0, "failed": 0}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = [pool.submit(mint_one, t) for t in tasks]
        for done, future in enumerate(as_completed(futures), 1):
            label, status, why = future.result()
            counts[status] += 1
            if status == "failed":
                print(f"FAIL {label}: {why}", flush=True)
            if done % 20 == 0:
                print("PROGRESS minted={minted} skip={skip} "
                      "failed={failed}".format(**counts), flush=True)
    print("DONE minted={minted} skip={skip} failed={failed}".format(**counts),
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
