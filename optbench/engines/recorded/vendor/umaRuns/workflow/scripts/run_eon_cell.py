#!/usr/bin/env python3
"""Run one eOn cell on the campaign oracle.

The pinned campaign arm ``eon_neb`` is climbing-image NEB: ``climbing_image_method``
on and ``ci_mmf`` off. That is CI-NEB. OCI-NEB is the same band with
``ci_mmf`` on (``--band ocineb``). Plain NEB is ``--band plain``. The
client at eOn 3.5.0 (094df5bb) does not treat the climbing-image flag as
the hybrid walk, and ``ci_mmf`` without it does not run.

The dimer arm is the improved dimer. Heyden's rotation is ``[Dimer]
improved = true``. ``opt_method`` is the rotation optimizer (``cg``), not
the word ``improved``. Translation is the ``[Optimizer]`` L-BFGS block.
The start geometry is the Cartesian midpoint, or the freezing-string peak
when ``--start fsm-guess`` is set. ``direction.dat`` is the endpoint
difference so the client's load displacement has a mode. ``--ordinary-dimer``
sets ``improved = false``.

``calls`` is ``total_force_calls`` from ``results.dat``. It is null when
that file was not written. ``seed_calls`` is the freezing-string cost of
an fsm start and is not an eOn force call. Validation, when
``validate_baseline_saddle`` is importable, is counted apart from ``calls``.
eOn 3.5.0 compares ``converged_force`` with its own default metric,
``norm``.
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

BANDS = {
    "plain": (False, False),
    "cineb": (True, False),
    "ocineb": (True, True),
}


def band_flags(band: str) -> tuple[bool, bool]:
    try:
        return BANDS[band]
    except KeyError as error:
        raise ValueError(
            "band must be plain, cineb, or ocineb; climbing_image_method "
            "alone is cineb"
        ) from error


def _bool(value: bool) -> str:
    return "true" if value else "false"


def config_text(job, model, charge, spin, engine, fmax, images, maxit, seed,
                band="cineb", dimer_improved=True):
    """INI for the pinned eonclient. Both NEB flags are always written."""
    lines = [
        "[Main]",
        "job = %s" % ("nudged_elastic_band" if job == "neb" else "saddle_search"),
        "random_seed = %d" % seed,
        "",
        "[Potential]",
        "potential = rgpot",
        "",
        "[RgpotPot]",
        "backend = uma",
        "model_path = %s" % model,
        "task_name = omol",
        "charge = %d" % charge,
        "multiplicity = %d" % spin,
        "engine_path = %s" % engine,
        "",
        "[Optimizer]",
        "opt_method = lbfgs",
        "max_iterations = %d" % maxit,
        "converged_force = %r" % fmax,
        "convergence_metric = norm",
        "",
    ]
    if job == "neb":
        climbing, mmf = band_flags(band)
        lines += [
            "[Nudged Elastic Band]",
            "images = %d" % images,
            "climbing_image_method = %s" % _bool(climbing),
            "ci_mmf = %s" % _bool(mmf),
            "initializer = sidpp",
            "minimize_endpoints = false",
            "",
        ]
    else:
        lines += [
            "[Saddle Search]",
            "min_mode_method = dimer",
            "client_displace_type = load",
            "displace_magnitude = 0.1",
            "",
            "[Dimer]",
            "improved = %s" % _bool(dimer_improved),
            "opt_method = cg",
            "",
        ]
    return "\n".join(lines)


def read_results(path: Path) -> dict:
    """``results.dat`` is ``value key``. The value may contain spaces."""
    out = {}
    if not path.is_file():
        return out
    for line in path.read_text().splitlines():
        parts = line.split()
        if len(parts) < 2:
            continue
        key = parts[-1]
        value = line[:line.rfind(key)].strip()
        if value:
            out[key] = value
    return out


def direction_text(reactant_positions, product_positions) -> str:
    """Endpoint difference, one atom per line, for ``direction.dat``."""
    if len(reactant_positions) != len(product_positions):
        raise ValueError("endpoint atom counts differ")
    rows = []
    for left, right in zip(reactant_positions, product_positions):
        rows.append("%.17g %.17g %.17g" % (
            right[0] - left[0], right[1] - left[1], right[2] - left[2]))
    return "\n".join(rows) + "\n"


def start_geometry(reactant, product, start, guess_cell):
    """Return ``(atoms, seed_calls)``. The midpoint costs no oracle call."""
    if start == "midpoint":
        atoms = reactant.copy()
        atoms.set_positions(0.5 * (reactant.get_positions() + product.get_positions()))
        return atoms, 0
    from ase.io import read

    guess = Path(guess_cell)
    atoms = read(guess / "fsm_guess.xyz")
    summary = json.loads((guess / "summary.json").read_text())
    return atoms, int(summary["fsm_wrapper_calls"])


def phase_calls(res: dict) -> dict:
    """Search versus preparation. A missing counter stays null."""
    def as_int(key):
        raw = res.get(key)
        if raw is None:
            return None
        return int(float(raw))

    total = as_int("total_force_calls")
    search = as_int("force_calls_neb")
    if search is None:
        search = as_int("force_calls_saddle")
    preparation = None
    if total is not None and search is not None and total >= search:
        preparation = total - search
    return {"calls": total, "search_calls": search, "preparation_calls": preparation}


def parse_args(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--job", choices=("neb", "dimer"), required=True)
    ap.add_argument("--band", choices=tuple(BANDS), default="cineb",
                    help="NEB band. cineb is climbing_image_method without ci_mmf")
    ap.add_argument("--ordinary-dimer", action="store_true",
                    help="improved = false. The campaign dimer arm does not set this")
    ap.add_argument("--reactant", type=Path, required=True)
    ap.add_argument("--product", type=Path, required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--task", default="omol")
    ap.add_argument("--fmax", type=float, default=0.0514221)
    ap.add_argument("--charge", type=int, default=0)
    ap.add_argument("--spin", type=int, default=1)
    ap.add_argument("--images", type=int, default=18)
    ap.add_argument("--max-iterations", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--start", choices=("midpoint", "fsm-guess"), default="midpoint")
    ap.add_argument("--guess-cell", type=Path, default=None)
    ap.add_argument("--eonclient", required=True)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--box", type=float, default=25.0)
    ap.add_argument("--timeout", type=float, default=2400.0)
    ap.add_argument("--validator-root", type=Path, default=None)
    ap.add_argument("--set", choices=("baker", "birkholz"), default=None)
    ap.add_argument("--manifest", type=Path, default=None,
                    help="native campaign manifest; its force_norm is the acceptance norm")
    ap.add_argument("--native-build", type=Path, default=None,
                    help="native build with libreadcon_db.so; selects validate_native_saddle")
    ap.add_argument("--cell", type=Path, required=True)
    args = ap.parse_args(argv)
    if args.start == "fsm-guess" and args.guess_cell is None:
        ap.error("--start fsm-guess needs --guess-cell")
    return args


def _validate(args, out, saddle, reactant, product):
    if args.validator_root is None or not out["converged"]:
        return
    try:
        from baseline_oracle import make_oracle
        from uma_baker24_fsm_ric import counting_calculator
        from validate_baseline_saddle import endpoint_barriers, validate
    except ImportError as error:
        out["validation_skipped"] = str(error)
        return
    base = make_oracle(args.model, args.task, args.charge, args.spin,
                       threads=args.threads, box=args.box)
    saddle.info.update({"charge": args.charge, "spin": args.spin})
    out.update(validate(saddle, counting_calculator(base), args.validator_root, args.fmax))
    if "val_energy_eV" in out:
        out.update(endpoint_barriers(
            counting_calculator(base), reactant, product,
            out["val_energy_eV"], args.charge, args.spin))


def main(argv=None) -> int:
    args = parse_args(argv)
    import os

    from ase.io import read, write

    work = args.cell / "eon"
    work.mkdir(parents=True, exist_ok=True)
    reactant, product = read(args.reactant), read(args.product)
    build = os.environ.get("GPR_NATIVE_BUILD", "")
    engine = os.environ.get("EON_ENGINE", "")
    if not engine:
        if not build:
            raise SystemExit("EON_ENGINE or GPR_NATIVE_BUILD is required")
        engine = str(Path(build) / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so")
    method = args.band if args.job == "neb" else (
        "dimer" if args.ordinary_dimer else "idimer")
    (work / "config.ini").write_text(config_text(
        args.job, args.model, args.charge, args.spin, engine, args.fmax,
        args.images, args.max_iterations, args.seed, band=args.band,
        dimer_improved=not args.ordinary_dimer))
    seed_calls = 0
    if args.job == "neb":
        for atoms, name in ((reactant, "reactant.con"), (product, "product.con")):
            atoms = atoms.copy()
            atoms.set_cell([float(args.box)] * 3)
            atoms.set_pbc(False)
            write(work / name, atoms, format="eon")
    else:
        guess, seed_calls = start_geometry(reactant, product, args.start, args.guess_cell)
        guess = guess.copy()
        guess.set_cell([float(args.box)] * 3)
        guess.set_pbc(False)
        write(work / "pos.con", guess, format="eon")
        (work / "direction.dat").write_text(direction_text(
            reactant.get_positions(), product.get_positions()))
    env = dict(os.environ, OMP_NUM_THREADS=str(args.threads))
    t0 = time.monotonic()
    timed_out = False
    try:
        proc = subprocess.run(
            [args.eonclient], cwd=work, capture_output=True, text=True,
            timeout=args.timeout, env=env)
        rc = proc.returncode
        (work / "eonclient.out").write_text(proc.stdout or "")
        (work / "eonclient.err").write_text(proc.stderr or "")
    except subprocess.TimeoutExpired as expired:
        timed_out = True
        rc = None
        (work / "eonclient.out").write_text(expired.stdout or "")
        (work / "eonclient.err").write_text(expired.stderr or "")
    wall = time.monotonic() - t0
    res = read_results(work / "results.dat")
    counts = phase_calls(res)
    saddle_file = work / ("sp.con" if args.job == "neb" else "saddle.con")
    reason = res.get("termination_reason")
    converged = (rc == 0 and not timed_out and saddle_file.is_file()
                 and reason in (None, "0", "0.0"))
    out = {
        "ok": bool(converged),
        "converged": bool(converged),
        "timed_out": timed_out,
        "calls": counts["calls"],
        "search_calls": counts["search_calls"],
        "preparation_calls": counts["preparation_calls"],
        "seed_calls": seed_calls,
        "wall_s": round(wall, 2),
        "oracle_threads": args.threads,
        "eon_job": args.job,
        "eon_method": method,
        "eon_termination_reason": reason,
        "eon_termination_reason_text": res.get("termination_reason_text"),
        "eon_returncode": rc,
        "start": args.start if args.job == "dimer" else "endpoints",
        "convergence_metric": "norm",
    }
    if out["calls"] is not None:
        out["total_calls"] = out["calls"] + seed_calls
    report = None
    if saddle_file.is_file():
        saddle = read(saddle_file, format="eon")
        saddle.set_cell([0, 0, 0])
        write(args.cell / "saddle.xyz", saddle)
        build = args.native_build or os.environ.get("GPR_NATIVE_BUILD")
        if build:
            certificate = work / "certificate"
            certificate.mkdir(exist_ok=True)
            write(certificate / "pos.con", saddle, format="eon")
            from eon_acceptance import measure_native_saddle
            try:
                report, note = measure_native_saddle(
                    certificate, out, build, {"potential": "uma"},
                    {"charge": args.charge, "spin": args.spin, "task": args.task},
                    args.model, engine, args.timeout)
            except Exception as error:
                report, note = None, "validate_native_saddle failed: %s" % error
            out["validation_measurement"] = note
        if report is None:
            _validate(args, out, saddle, reactant, product)
            out.setdefault("validation_measurement", out.get(
                "validation_skipped", "validate_baseline_saddle"))
    from eon_acceptance import (
        decide, effective_force_norm, eon_optimizer_stop, paper_settings, settings_for,
    )
    if args.manifest:
        settings = settings_for(json.loads(args.manifest.read_text()))
    elif args.set:
        settings = paper_settings(args.set)
    else:
        settings = settings_for({"force_tolerance": args.fmax})
    out["optimizer_stop"] = eon_optimizer_stop(
        args.job, float(settings["force_tolerance"]), bool(converged),
        reason, res.get("termination_reason_text"))
    validation = report or {}
    if not validation and "val_n_imaginary" in out:
        validation = {
            "max_force_eV_per_A": out.get("val_fmax_eV_A"),
            "n_imaginary": out.get("val_n_imaginary"),
            "n_unresolved_vibrational_modes": out.get("val_n_unresolved"),
        }
    if args.set:
        accepted, _native = decide(args.set, settings, validation, bool(converged))
        out["accepted"] = accepted
        out["acceptance_force_norm"] = effective_force_norm(args.set, settings)
    else:
        out["accepted"] = None
        out["acceptance_skipped"] = (
            "set not given; native_saddle_accepted was not applied"
        )
    (args.cell / "eon_result.json").write_text(
        json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps(out, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
