# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""One Hermes dimer cell, GP or reference.

Always leaves a result.json. A cell that does not finish records the
reason: a saddle search that cannot carry a system is a result about
the method, and dropping it would flatter whichever method fails.
"""

import argparse
import json
import os
import re
import shutil
import sys
import subprocess
import time
from pathlib import Path

# "total number of image evaluations: N" after relaxation phases, or
# "(N image evaluations)" when the start point is already converged.
_CALLS = re.compile(r"total number of image evaluations:\s*(\d+)|\((\d+) image evaluations\)")
_GP_CALLS = re.compile(r"^Oracle calls:\s*(\d+)", re.MULTILINE)
_CONV = re.compile(r"^Converged:\s*(\w+)", re.MULTILINE)
_ENERGY = re.compile(r"^Saddle energy \(eV\):\s*(-?\d+\.?\d*)", re.MULTILINE)
_ENERGY_ZERO = re.compile(
    r"^Saddle energy zero-level \(eV\):\s*(-?\d+\.?\d*)", re.MULTILINE)
_PHASES = re.compile(r"after (\d+) relaxation phases")


def cell_environment(cell: Path, blas_coretype: str = "Haswell") -> dict:
    """Give the cell private scratch for the compiled-model caches.

    Inductor keys its cache directory by content hash under a single
    per-user path, and the AOTI loader unpacks a package into the
    process temp dir. Cells that share a composition therefore share
    both, and running many at once has them reading a tree another
    process is still writing. The observed symptom is an abort inside
    the compiled kernel ("index out of bounds") that moves between
    cells from run to run rather than tracking any one geometry, which
    is a race and not a property of the chemistry.
    """
    env = dict(os.environ)
    scratch = cell / "torch-scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    env["TMPDIR"] = str(scratch)
    env["TORCHINDUCTOR_CACHE_DIR"] = str(scratch / "inductor")
    env["TRITON_CACHE_DIR"] = str(scratch / "triton")
    # One dense-algebra thread and one OpenBLAS kernel family on every
    # node, so two nodes round the same cell the same way.
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["OPENBLAS_CORETYPE"] = blas_coretype
    return env


def local_archive(cell: Path) -> Path | None:
    """A node-local directory for the observation archive.

    The archive is an LMDB, which is a memory map, and the campaign
    tree usually sits on a shared filesystem. A map backed over NFS can
    be invalidated under the process: the driver dies with a bus error
    on a non-existent physical address inside mdb_get, after however
    many hours it had already spent. Keeping the map on node-local disk
    and copying the finished archive back keeps the record without
    putting the run on the network.
    """
    base = os.environ.get("SLURM_TMPDIR") or os.environ.get("TMPDIR_LOCAL")
    if not base:
        base = "/tmp"
    root = Path(base) / ("gpr-obs-%s" % os.environ.get("SLURM_JOB_ID", "local"))
    try:
        d = root / cell.name
        d.mkdir(parents=True, exist_ok=True)
        return d
    except OSError:
        return None


def run_gp(args, cell: Path) -> dict:
    archive = local_archive(cell)
    cmd = [
        args.driver,
        "--pos", args.pos,
        # gprd names the initial mode --orient, and takes its scalar
        # settings as a params blob rather than as flags.
        "--orient", args.direction,
        "--config", args.params,
        "--potential", "uma",
        "--model", args.model,
        "--task-name", args.task,
        "--uma-charge", str(args.charge),
        "--uma-spin", str(args.spin),
        # Convergence is the params blob's to state: it carries both
        # finalConvergenceForce and convergenceForceNorm from the
        # published settings. --convergence-force-norm names a norm
        # (l2|linf|max_force_on_atom), never a threshold, so passing the
        # numeric cut here is rejected outright.
        "--uncertainty-mode", "map",
        "--hyperparameter-mode", "scg",
        # The band campaign's GP: ZBL profile and prior mean, no output
        # normalisation. The likelihood noise stays at the params blob's
        # fixed value: the oracle is deterministic, and a learned noise
        # absorbs the surrogate's misfit as a floor on the posterior force
        # uncertainty that the trust hand-off can never get under.
        "--gp-model-profile", "gprd_zbl",
        "--gp-zbl-prior-mean", "true",
        "--gp-hssvd", "true",
        "--gp-no-output-norm", "true",
        # The book: every true energy and force the oracle returned is
        # archived, pruned rows included, so the campaign can say what
        # it sampled rather than only what the model kept.
        "--gp-observation-archive", str(archive or "auto"),
        *args.gprd_arg,
    ]
    # The dimer's active set is a size cap on the local posterior,
    # passed only when the campaign pins one.
    if args.active_set:
        cmd += ["--gp-hssvd-local-active-set-size", str(args.active_set)]
    # The band that placed this guess already paid for its observations;
    # the dimer starts its training set from them.
    if args.seed_archive:
        cmd += ["--gp-seed-archive", str(args.seed_archive)]
    # The driver restores whatever observation archive it finds, so a
    # rerun that kept one would resume a search bought under an earlier
    # configuration and report its oracle count as the cost of a search
    # from scratch. Cleared here rather than declared as a rule output:
    # a cell does not always write the archive, and snakemake treats a
    # declared output that never appears as a failed job.
    for stale in (cell / "obs-archive", cell / "dimer-trace"):
        if stale.exists():
            shutil.rmtree(stale, ignore_errors=True)
    _clear_stale_mpi(cell)
    # Streamed to disk rather than captured in memory. A driver whose
    # output only appears when it exits leaves a running cell with
    # nothing to look at, and a slow cell is then indistinguishable
    # from a stalled one for as long as it runs.
    (cell / "argv.txt").write_text(" ".join(cmd) + "\n")
    (cell / "env.json").write_text(json.dumps(
        {k: cell_environment(cell, args.blas_coretype)[k] for k in
         ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OPENBLAS_CORETYPE")},
        indent=1) + "\n")
    out_path, err_path = cell / "gprd.out", cell / "gprd.err"
    t0 = time.time()
    with open(out_path, "w") as fo, open(err_path, "w") as fe:
        try:
            proc = subprocess.run(cmd, stdout=fo, stderr=fe, text=True,
                                  timeout=args.timeout, cwd=str(cell),
                                  env=cell_environment(cell, args.blas_coretype))
        finally:
            fo.flush(); fe.flush()
    wall = time.time() - t0
    # gprd reports its run on stderr and leaves stdout empty, so the
    # convergence line, the evaluation count and the saddle energy all
    # arrive on the error stream. Scan both rather than pick one.
    # Parse before the archive copy-back: a hung or killed copy left
    # 12_h2co with a finished gprd.err and no result.json.
    out = out_path.read_text(errors="replace") + "\n" + err_path.read_text(errors="replace")
    calls = _CALLS.search(out) or _GP_CALLS.search(out)
    conv = _CONV.search(out)
    if proc.returncode == 0 and calls:
        energy = _ENERGY.search(out)
        zero = _ENERGY_ZERO.search(out)
        phases = _PHASES.search(out)
        record = {
            "ok": True,
            "wall_s": round(wall, 2),
            "converged": bool(conv and conv.group(1).lower() == "yes"),
            "calls": int(next(g for g in calls.groups() if g)),
            "phases": int(phases.group(1)) if phases else 0,
            "saddle_energy_eV": float(energy.group(1)) if energy else None,
            "saddle_energy_zero_eV": float(zero.group(1)) if zero else None,
            "argv": cmd,
        }
    else:
        tail = (err_path.read_text(errors="replace") or out).strip().splitlines()
        record = {
            "ok": False,
            "wall_s": round(wall, 2),
            "reason": "exit %d: %s" % (proc.returncode,
                                       tail[-1][:200] if tail else "no output"),
        }
    # Bring the finished archive back beside the cell. The record is
    # part of the deposit; the map only had to stay off the network
    # while it was live.
    if archive is not None and archive.exists():
        dest = cell / "obs-archive"
        shutil.rmtree(dest, ignore_errors=True)
        try:
            shutil.copytree(archive, dest)
        except OSError as exc:
            print("archive copy-back failed: %s" % exc, file=sys.stderr)
        shutil.rmtree(archive, ignore_errors=True)
    return record


def _clear_stale_mpi(cell):
    """Drop OpenMPI session directories left by an earlier node.

    The driver runs with TMPDIR set to the cell, so OpenMPI puts its
    session directory there. One left behind by a run on a different
    node is not reusable, and a driver that finds it blocks before it
    writes its first file: the cell then holds nothing but the scratch
    directory while the scheduler reports the job as running.
    """
    scratch = cell / "torch-scratch"
    if not scratch.is_dir():
        return
    for entry in scratch.glob("ompi.*"):
        shutil.rmtree(entry, ignore_errors=True)


def _spill(cell, exp, tag):
    """Write a timed-out driver's partial output next to the cell.

    A cell that used its whole budget is the one whose trace is worth
    reading, and the driver's output is otherwise written only after it
    returns.
    """
    for suffix, blob in (("out", exp.stdout), ("err", exp.stderr)):
        if not blob:
            continue
        if isinstance(blob, bytes):
            blob = blob.decode("utf-8", "replace")
        (cell / (tag + "." + suffix)).write_text(blob)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cell", type=Path, required=True)
    ap.add_argument("--arm", required=True)
    ap.add_argument("--kind", choices=("gp",), required=True)
    ap.add_argument("--driver", required=True)
    ap.add_argument("--pos", required=True)
    ap.add_argument("--direction", required=True)
    ap.add_argument("--params", required=True,
                    help="gprd params blob (params.bin)")
    ap.add_argument("--gprd-arg", action="append", default=[],
                    help="additional gprd flag or value, repeatable; an arm's "
                         "gprd_args list arrives here in order")
    ap.add_argument("--active-set", type=int, default=0)
    ap.add_argument("--blas-coretype", default="Haswell",
                    help="OpenBLAS kernel family pinned on every node")
    ap.add_argument("--seed-archive", type=Path, default=None,
                    help="observation archive of the band that placed the guess")
    ap.add_argument("--model", required=True)
    ap.add_argument("--task", default="omol")
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--fmax", type=float, required=True,
                    help="Recorded with the cell; the driver reads the "
                         "threshold from the params blob.")
    ap.add_argument("--guess-report", type=Path, default=None,
                    help="guess.json from the staging band; its oracle "
                         "calls are part of the single-ended cost")
    ap.add_argument("--timeout", type=int, default=14400)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    cell = args.cell
    cell.mkdir(parents=True, exist_ok=True)
    record = {"arm": args.arm, "label": cell.name, "kind": args.kind}
    try:
        record.update(run_gp(args, cell))
    except subprocess.TimeoutExpired as exp:
        _spill(cell, exp, "gprd")
        record.update({"ok": False, "reason": "timeout"})
    except Exception as exc:  # a crashed cell is still a data point
        record.update({"ok": False, "reason": f"{type(exc).__name__}: {exc}"})

    # A single-ended search that needs a band to place its guess costs
    # what the band cost as well. Report both halves and the sum rather
    # than the refinement alone, which prices only half the method.
    if args.guess_report and args.guess_report.exists():
        try:
            g = json.loads(args.guess_report.read_text())
        except ValueError:
            g = {}
        bc = g.get("band_calls")
        if bc is not None:
            record["band_calls"] = bc
            if isinstance(record.get("calls"), int):
                record["total_calls"] = bc + record["calls"]
        if g.get("band_ci_true_fmax") is not None:
            record["band_ci_true_fmax"] = g["band_ci_true_fmax"]

    # Snakemake may declare obs-archive as a directory output. gprd
    # --gp-observation-archive auto may not create it (USE_READCON_DB
    # off, or rkrdb open fails). An empty dir still satisfies the rule;
    # a missing one deletes a finished result.json and reruns the cell.
    (cell / "obs-archive").mkdir(exist_ok=True)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
