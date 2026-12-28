# /// script
# requires-python = ">=3.11"
# dependencies = ["ase>=3.23"]
# ///
#!/usr/bin/env python3
"""Run one (endpoint set, method, cell) of the comparison matrix.

Always writes a result. A method that cannot finish a cell is reporting
something about the method, and a run that leaves no file behind is
indistinguishable downstream from a run nobody started: the aggregate
then averages over whatever happens to remain and reports it as though
every cell had been attempted.

So a crash, a non-zero exit and a timeout all produce ``ok: false`` with
the reason, and the row survives into the table.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import os
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

# gprn prints these; mlfsm's driver writes summary.json instead.
_GP_CALLS = re.compile(r"Oracle calls \(to convergence\):\s*(\d+)")
_GP_CONV = re.compile(r"Converged:\s*(\w+)")
_GP_FWD = re.compile(r"Barrier energy \(eV\):\s*([-\d.eE+]+)")
_GP_REV = re.compile(r"Reverse barrier \(eV\):\s*([-\d.eE+]+)")
# The failure that separates the coordinate systems, worth naming rather
# than folding into a generic non-zero exit.
_BACKTRANSFORM = re.compile(r"Back transformation did not converge")


def write_plain_multiframe(reactant, product, path: Path) -> None:
    """mlfsm reads ONE multi-frame initial.xyz: frame 0 then frame 1.

    Two single-frame files leave it with a zero-length string and a node
    growth loop that never terminates while reporting DIST: 0.000.
    """
    lines = []
    for atoms in (reactant, product):
        lines.append("%d" % len(atoms))
        lines.append("")
        for sym, pos in zip(atoms.get_chemical_symbols(), atoms.get_positions()):
            lines.append("%s      %.15f     %.15f     %.15f" % (sym, *pos))
    path.write_text("\n".join(lines) + "\n")


def arithmetic_environment(args) -> dict:
    """Pin what decides whether two runs of a cell are the same arithmetic.

    A fixed dense-algebra thread count, and one OpenBLAS kernel family on
    every node: the library otherwise selects kernels by the host
    processor, and two nodes of one cluster then round differently, so
    the same cell diverged within a few outer iterations between them.
    The thread count is part of the recorded arithmetic environment.
    """
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = str(args.linalg_threads)
    env["OPENBLAS_NUM_THREADS"] = str(args.linalg_threads)
    env["OPENBLAS_CORETYPE"] = args.blas_coretype
    return env


def run_fsm(args, cell: Path) -> dict:
    from ase.io import read

    rxn = cell / "rxn"
    rxn.mkdir(parents=True, exist_ok=True)
    write_plain_multiframe(read(args.reactant), read(args.product),
                           rxn / "initial.xyz")
    (rxn / "chg").write_text("%d\n" % args.charge)
    (rxn / "mult").write_text("%d\n" % args.spin)

    cmd = [sys.executable, args.driver, str(cell),
           "--model", args.model, "--task", args.task,
           "--fmax", str(args.fmax), "--seed", str(args.seed),
           "--threads", str(args.linalg_threads),
           "--box", str(args.box)]
    if args.validator_root:
        cmd += ["--validator-root", str(args.validator_root)]
    _clear_book(cell)
    _clear_stale_mpi(cell)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=args.timeout, env=arithmetic_environment(args))
    wall = time.time() - t0
    blob = (proc.stdout or "") + (proc.stderr or "")
    (cell / "fsm.out").write_text(proc.stdout or "")
    (cell / "fsm.err").write_text(proc.stderr or "")
    summary = cell / "summary.json"
    if proc.returncode == 0 and summary.is_file():
        d = json.loads(summary.read_text())
        return {
            "ok": True, "wall_s": round(wall, 2),
            "converged": bool(d.get("ts_converged")),
            "calls": d.get("total_wrapper_calls"),
            "string_calls": d.get("fsm_wrapper_calls"),
            "refine_calls": d.get("ts_wrapper_calls"),
            "forward_barrier_eV": d.get("forward_barrier_eV"),
            "reverse_barrier_eV": d.get("reverse_barrier_eV"),
            "seed": d.get("seed"),
            **{k: v for k, v in d.items()
               if k.startswith("val") or k == "validator_sha256"},
        }
    reason = "back transformation did not converge" \
        if _BACKTRANSFORM.search(blob) else \
        "exit %d: %s" % (proc.returncode, blob.strip().splitlines()[-1][:200]
                         if blob.strip() else "no output")
    return {"ok": False, "wall_s": round(wall, 2), "reason": reason}


def run_sella(args, cell: Path) -> dict:
    """Sella order-1 saddle search; see run_sella_cell.py for the settings."""
    cmd = [sys.executable, args.driver, "--cell", str(cell),
           "--reactant", str(args.reactant), "--product", str(args.product),
           "--model", args.model, "--task", args.task, "--fmax", str(args.fmax),
           "--charge", str(args.charge), "--spin", str(args.spin),
           "--start", args.start, "--threads", str(args.linalg_threads),
           "--box", str(args.box)]
    if args.guess_cell:
        cmd += ["--guess-cell", str(args.guess_cell)]
    if args.validator_root:
        cmd += ["--validator-root", str(args.validator_root)]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=args.timeout, env=arithmetic_environment(args))
    (cell / "sella.out").write_text(proc.stdout or "")
    (cell / "sella.err").write_text(proc.stderr or "")
    res = cell / "sella_result.json"
    if proc.returncode == 0 and res.is_file():
        d = json.loads(res.read_text())
        d["wall_s"] = round(time.time() - t0, 2)
        return d
    tail = (proc.stderr or proc.stdout or "").strip().splitlines()
    return {"ok": False, "wall_s": round(time.time() - t0, 2),
            "reason": "exit %d: %s" % (proc.returncode,
                                       tail[-1][:200] if tail else "no output")}


def run_mlneb(args, cell: Path) -> dict:
    """CatLearn ML-NEB; see run_catlearn_cell.py for the settings."""
    cmd = [sys.executable, args.driver, "--cell", str(cell),
           "--reactant", str(args.reactant), "--product", str(args.product),
           "--model", args.model, "--task", args.task, "--fmax", str(args.fmax),
           "--charge", str(args.charge), "--spin", str(args.spin),
           "--threads", str(args.linalg_threads), "--box", str(args.box),
           "--wall-s", str(max(60.0, args.timeout - 300.0))]
    if args.validator_root:
        cmd += ["--validator-root", str(args.validator_root)]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=args.timeout, env=arithmetic_environment(args))
    (cell / "mlneb.out").write_text(proc.stdout or "")
    (cell / "mlneb.err").write_text(proc.stderr or "")
    res = cell / "mlneb_result.json"
    if proc.returncode == 0 and res.is_file():
        d = json.loads(res.read_text())
        d["wall_s"] = round(time.time() - t0, 2)
        return d
    tail = (proc.stderr or proc.stdout or "").strip().splitlines()
    return {"ok": False, "converged": False, "wall_s": round(time.time() - t0, 2),
            "reason": "exit %d: %s" % (proc.returncode,
                                       tail[-1][:200] if tail else "no output")}


def run_eon(args, cell: Path) -> dict:
    """eOn NEB or dimer; see run_eon_cell.py."""
    cmd = [sys.executable, args.driver, "--cell", str(cell), "--job", args.eon_job,
           "--reactant", str(args.reactant), "--product", str(args.product),
           "--model", args.model, "--task", args.task, "--fmax", str(args.fmax),
           "--charge", str(args.charge), "--spin", str(args.spin),
           "--threads", str(args.linalg_threads), "--box", str(args.box),
           "--eonclient", args.eonclient, "--timeout", str(max(60.0, args.timeout - 300.0))]
    cmd += ["--start", args.start]
    if args.guess_cell:
        cmd += ["--guess-cell", str(args.guess_cell)]
    if args.validator_root:
        cmd += ["--validator-root", str(args.validator_root)]
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=args.timeout, env=arithmetic_environment(args))
    (cell / "eon.out").write_text(proc.stdout or "")
    (cell / "eon.err").write_text(proc.stderr or "")
    res = cell / "eon_result.json"
    if proc.returncode == 0 and res.is_file():
        d = json.loads(res.read_text())
        d["wall_s"] = round(time.time() - t0, 2)
        return d
    tail = (proc.stderr or proc.stdout or "").strip().splitlines()
    return {"ok": False, "converged": False, "wall_s": round(time.time() - t0, 2),
            "reason": "exit %d: %s" % (proc.returncode,
                                       tail[-1][:200] if tail else "no output")}


def run_gp(args, cell: Path) -> dict:
    cmd = [args.driver,
           "--reactant", args.reactant, "--product", args.product,
           # Band mode and MMF are per-arm, not fixed: gp_oie and gp_aie
           # are two arms of the same comparison and differ only here.
           "--nebmode", args.nebmode, "--use-mmf", args.use_mmf,
           "--nimages", str(args.nimages),
           "--converged-force", str(args.fmax), "--max-iterations", "1000",
           "--climbing-image", "true", "--idpp", "true",
           "--sidpp", "true", "--sidpp-geodesic", "true",
           "--potential", "uma", "--model", args.model,
           "--task-name", args.task,
           "--uma-charge", str(args.charge), "--uma-spin", str(args.spin),
           # The model profile and the three knobs below are the set the
           # reference board converged the whole Baker set with. Running
           # the EXTENDED default with hand-set conditioning knobs
           # instead stops short: the same cell ends not-converged at 20
           # oracle calls with a barrier 1.4 eV above the reference.
           # gprd_zbl is a preset, so it must be passed rather than
           # reassembled knob by knob.
           "--gp-model-profile", "gprd_zbl",
           "--gp-zbl-prior-mean", "true",
           "--gp-learn-noise", args.learn_noise,
           "--seed-full-chain", "true",
           # The band is relaxed on the surrogate; a geometric spring
           # would fight the interpolation the profile assumes.
           "--geometric-spring", "false",
           # eOn's spring ceiling; the energy-weighted taper varies k between
           # 0.1*k_max and k_max. At 0.1 a steep exothermic band tears within
           # one relaxation and the climbing image never activates.
           "--spring-constant", args.spring_constant,
           "--ls-prior", args.ls_prior,
           "--hyperparameter-mode", args.hyper_mode,
           # Adaptive pruning is part of the method the paper derives,
           # not a tuning knob: without it the training set grows without
           # bound and every outer iteration costs more than the last.
           # The cost is O(((3N+1)n)^3), so the largest system pays most,
           # and 09_parentdielsalder at 16 atoms ran 19.9 s per oracle
           # call unpruned against 1.1 s for a 7-atom cell.
           "--gp-adaptive-prune", args.adaptive_prune,
           # A ceiling on training observations. Unbounded, the kernel
           # order climbs past 150 rows times (1 + 3 natoms) and the
           # append cost makes the run quartic in outer iterations; the
           # oracle is under one percent of wall on every slow cell.
           "--gp-adaptive-prune-max", str(args.prune_max),
           # The inner band stepper is declared, not left to the build.
           # The default engine changes with whether rgmin is compiled
           # in, and the two disagree on whether a step is ever taken.
           "--neb-band-engine", args.band_engine,
           "--linalg-threads", str(args.linalg_threads),
           "--gp-hssvd", "true" if args.hssvd_solver else "false",
           *args.gprn_arg,
           # Recorded rather than left to a default: a campaign
           # that cannot say which seed it ran under cannot be
           # repeated, and the driver takes one.
           "--seed", str(args.seed),
           "--gp-observation-archive", "auto",
           "--output", str(cell / "gpr_neb_out.h5"),
           "--write-con", str(cell / "neb.con")]
    if args.mpi_ranks:
        # The GP boards' launch: an srun step inside the job (or mpirun
        # outside Slurm), one kernel thread and --linalg-threads per rank.
        from types import SimpleNamespace

        from native_launch import native_command

        cmd = native_command(
            SimpleNamespace(mpi_ranks=args.mpi_ranks, threads_per_rank=args.linalg_threads,
                            mpi_cpu_list=None, kernel_execution_settings={"kernel_threads": 1}),
            cmd)
    _clear_book(cell)
    _clear_stale_mpi(cell)
    t0 = time.time()
    proc = subprocess.run(cmd, capture_output=True, text=True,
                          timeout=args.timeout, env=arithmetic_environment(args))
    wall = time.time() - t0
    # A setting that defaults to something other than what the board uses
    # is invisible in the numbers and shows up only as an odd cost. Keep
    # the argv with the result so it can be checked afterwards.
    (cell / "argv.txt").write_text(" ".join(cmd) + "\n")
    (cell / "env.json").write_text(json.dumps(
        {k: arithmetic_environment(args)[k] for k in
         ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OPENBLAS_CORETYPE")},
        indent=1) + "\n")
    out = proc.stdout or ""
    (cell / "gprn.out").write_text(out)
    (cell / "gprn.err").write_text(proc.stderr or "")
    calls = _GP_CALLS.search(out)
    conv = _GP_CONV.search(out)
    if proc.returncode == 0 and calls:
        fwd, rev = _GP_FWD.search(out), _GP_REV.search(out)
        return {
            "ok": True, "wall_s": round(wall, 2),
            "converged": bool(conv and conv.group(1) == "yes"),
            "calls": int(calls.group(1)),
            "forward_barrier_eV": float(fwd.group(1)) if fwd else None,
            "reverse_barrier_eV": float(rev.group(1)) if rev else None,
            "argv": cmd,
        }
    tail = (proc.stderr or out).strip().splitlines()
    return {"ok": False, "wall_s": round(wall, 2),
            "reason": "exit %d: %s" % (proc.returncode,
                                       tail[-1][:200] if tail else "no output")}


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


def _clear_book(cell):
    """Drop any observation archive left in a cell.

    Every arm restores whatever archive it finds, so a rerun that kept
    one resumes a search bought under an earlier configuration and
    reports its oracle count as the cost of a search from scratch.
    Cleared here rather than declared as a rule output: a cell does not
    always write the archive, and snakemake treats a declared output
    that never appears as a failed job.
    """
    for stale in (cell / "obs-archive", cell / "dimer-trace"):
        if stale.exists():
            shutil.rmtree(stale, ignore_errors=True)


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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cell", type=Path, required=True)
    ap.add_argument("--arm", required=True)
    ap.add_argument("--nebmode", default="gp_oie",
                    help="gprn --nebmode for a gp arm")
    ap.add_argument("--use-mmf", default="true",
                    help="gprn --use-mmf for a gp arm")
    ap.add_argument("--nimages", type=int, default=18)
    ap.add_argument("--kind", choices=("fsm", "gp", "sella", "mlneb", "eon"), required=True)
    ap.add_argument("--driver", required=True)
    ap.add_argument("--reactant", required=True)
    ap.add_argument("--product", required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="omol")
    ap.add_argument("--fmax", type=float, default=0.0514221)
    ap.add_argument("--hyper-mode", default="scg",
                    help="gprn/gprd --hyperparameter-mode: scg, "
                         "map_lbfgs, inla, rgmin_scg, rgmin:<method>")
    ap.add_argument("--spring-constant", default="5.0",
                    help="NEB spring constant ceiling k_max in eV/A^2")
    ap.add_argument("--learn-noise", default="false",
                    help="learn the likelihood noise (the oracle is deterministic; "
                    "a learned noise floors every variance gate)")
    ap.add_argument("--ls-prior", default="true",
                    help="two-sided log-Gaussian length-scale prior")
    ap.add_argument("--seed", type=int, default=42,
                    help="driver RNG seed, recorded in argv")
    ap.add_argument("--adaptive-prune", default="true",
                    help="bound the training set; see SI S4")
    ap.add_argument("--band-engine", default="internal-lbfgs",
                    help="inner band stepper passed as --neb-band-engine")
    ap.add_argument("--gprn-arg", action="append", default=[],
                    help="additional gprn flag or value, repeatable; an arm's "
                         "gprn_args list arrives here in order")
    ap.add_argument("--hssvd-solver", type=lambda v: str(v).lower() in ("1", "true", "yes"),
                    default=True,
                    help="GP solve backend passed as --gp-hssvd: true = stable basis, false = Cholesky")
    ap.add_argument("--blas-coretype", default="Haswell",
                    help="OpenBLAS kernel family pinned on every node")
    ap.add_argument("--linalg-threads", type=int,
                    default=int(os.environ.get("SLURM_CPUS_PER_TASK", "1")),
                    help="dense linear-algebra threads passed as --linalg-threads "
                         "and exported to OpenMP and OpenBLAS; defaults to the "
                         "allocated CPUs of the job")
    ap.add_argument("--prune-max", type=int, default=0,
                    help="training-observation ceiling; 0 leaves it unbounded")
    ap.add_argument("--mpi-ranks", type=int, default=None,
                    help="launch the gp driver on this many MPI ranks, "
                         "--linalg-threads threads each, as the GP boards do")
    ap.add_argument("--box", type=float, default=25.0,
                    help="cubic molecular box of the potential package (fsm and sella kinds)")
    ap.add_argument("--eon-job", choices=("neb", "dimer"), default="neb")
    ap.add_argument("--eonclient", default=os.environ.get("EONCLIENT", "eonclient"),
                    help="eonclient binary (eon kind)")
    ap.add_argument("--validator-root", type=Path,
                    default=os.environ.get("GPR_OPTIM_SOURCE") or None,
                    help="gpr_optim source tree whose scripts/validate_saddle.py "
                         "certifies a baseline's saddle (fsm and sella kinds)")
    ap.add_argument("--start", choices=("midpoint", "fsm-guess"), default="midpoint",
                    help="sella start: linear midpoint of the endpoints, or the "
                         "freezing-string peak from --guess-cell")
    ap.add_argument("--guess-cell", type=Path, default=None,
                    help="finished fsm cell holding fsm_guess.xyz and summary.json")
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--timeout", type=float, default=21600)
    args = ap.parse_args(argv)

    cell = args.cell
    cell.mkdir(parents=True, exist_ok=True)
    # Snakemake declares obs-archive as a directory output so a rerun
    # starts from an empty book. gprn --gp-observation-archive auto
    # may not create that directory (USE_READCON_DB off, or rkrdb
    # open fails). An empty dir still satisfies the rule; a missing
    # one deletes a finished result.json and reruns the cell.
    label = cell.name
    rec = {"endpoint_set": cell.parent.parent.name, "arm": args.arm,
           "label": label, "kind": args.kind}
    try:
        got = {"fsm": run_fsm, "gp": run_gp, "sella": run_sella, "mlneb": run_mlneb, "eon": run_eon}[args.kind](args, cell)
    except subprocess.TimeoutExpired as exp:
        _spill(cell, exp, "gprn")
        got = {"ok": False, "reason": "timeout after %.0fs" % args.timeout}
    except Exception as exc:
        got = {"ok": False, "reason": "%s: %s" % (type(exc).__name__, exc)}
    rec.update(got)
    (cell / "obs-archive").mkdir(exist_ok=True)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(rec, indent=2, sort_keys=True) + "\n")
    print(json.dumps(rec, sort_keys=True))
    # The cell ran; whether the method finished is data, not an error.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
