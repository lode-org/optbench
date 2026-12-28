#!/usr/bin/env python3
"""Public GP adapters must record a real failure without inventing calls."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = (
    ROOT / "run_aenet_gpr_cell.py",
    ROOT / "run_gpatom_aidneb_cell.py",
    ROOT / "run_gpatom_aidts_cell.py",
    ROOT / "run_mlneb_cell.py",
    ROOT / "run_gpr_calculator_cell.py",
)


def check(script: Path, tmp: Path) -> None:
    out = tmp / f"{script.stem}.json"
    command = [
        sys.executable,
        str(script),
        "--label",
        "01_hcn",
        "--out",
        str(out),
        "--record-error",
        "ImportError: public API probe",
    ]
    if script.name == "run_gpr_calculator_cell.py":
        command.extend(["--gpr-root", str(tmp)])
    rc = subprocess.run(command, capture_output=True, text=True, check=False)
    assert rc.returncode == 1, (script.name, rc.returncode, rc.stderr[-400:])
    rec = json.loads(out.read_text())
    assert rec["ok"] is False, rec
    assert rec["calls"] is None, rec
    assert rec["converged"] is None, rec
    assert rec["fmax"] == 0.0514221, rec
    assert rec["error"] == "ImportError: public API probe", rec
    assert rec.get("oci_neb") is False, rec
    assert rec["calls"] is None, rec
    stop = rec.get("stop") or {}
    assert stop.get("kind") == "recorded_error", rec
    assert stop.get("kind") != "evaluation_cap", rec
    print("ok", script.name, rec["engine"], stop["kind"])


def check_parser(tmp: Path) -> None:
    parser = ROOT / "parse_dlfind_gprts.py"
    log = tmp / "empty.log"
    out = tmp / "empty.json"
    log.write_text("DL-FIND died before the gradient loop\n")
    rc = subprocess.run(
        [sys.executable, str(parser), str(log), str(out), "01_hcn"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert rc.returncode == 1, rc.stderr
    rec = json.loads(out.read_text())
    assert rec["ok"] is False, rec
    assert rec["calls"] is None, rec
    log2 = tmp / "done.log"
    out2 = tmp / "done.json"
    log2.write_text(
        "\n".join(
            [
                "Optimisation algorithm: GPRTS",
                "Coordinate system: Cartesian coordinates",
                "Optimisation converged",
                "Number of energy evaluations on this processor ..... 17",
                "Final converged energy: -1.5",
                "RMS grad 1.0E-04 Target: 3.0E-04",
                "Eigenmode not converged yet",
            ]
        )
        + "\n"
    )
    rc = subprocess.run(
        [sys.executable, str(parser), str(log2), str(out2), "01_hcn"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert rc.returncode == 0, (rc.returncode, rc.stderr, rc.stdout)
    rec = json.loads(out2.read_text())
    assert rec["ok"] is True, rec
    assert rec["calls"] == 17, rec
    assert rec["calls_mode_hunt"] == 1, rec
    assert rec["calls_after_eigenmode"] == 16, rec
    print("ok", parser.name)


def _load_apply(rec: dict) -> dict:
    sys.path.insert(0, str(ROOT))
    from public_gp_runtime import apply_run_accounting

    apply_run_accounting(rec)
    apply_run_accounting(rec)
    return rec


def check_caps() -> None:
    cap = _load_apply(
        {
            "engine": "matersim_gpr_calculator",
            "steps": 400,
            "wall_s": 2700,
            "n_images": 8,
            "nsteps": 401,
            "library_converged": False,
            "error": None,
            "calls": 47,
            "ok": False,
            "validation": {"meets_fmax": False, "crest_fmax": 2.448},
        }
    )
    assert cap["stop"]["kind"] == "evaluation_cap", cap["stop"]
    assert cap["stop"]["budget_exhausted"] is True, cap["stop"]
    assert cap["calls"] == 47, cap
    assert "launch_public_gp_cell.sh gpr-calculator" in cap["limits"]["argv_matches"]
    assert "launch_gpr_calculator_smoke.sh" not in cap["limits"]["argv_matches"]
    assert cap["limits"]["overridden_from_script_defaults"] == ["wall_s"], cap["limits"]

    miss = _load_apply(
        {
            "engine": "matersim_gpr_calculator",
            "steps": 400,
            "wall_s": 2700,
            "n_images": 8,
            "nsteps": 1,
            "library_converged": True,
            "error": None,
            "calls": 19,
            "ok": False,
            "validation": {"meets_fmax": False, "crest_fmax": 0.052557},
        }
    )
    assert miss["stop"]["kind"] == "criterion_miss", miss["stop"]
    assert miss["stop"]["kind"] != "evaluation_cap"

    failed = _load_apply(
        {
            "engine": "dtu_catlearn_mlneb",
            "steps": 400,
            "ml_steps": 400,
            "wall_s": 2700,
            "n_images": 8,
            "error": "ValueError: same calculator",
            "traceback": "Traceback (most recent call last):\n",
            "calls": 163,
            "ok": False,
            "library_converged": None,
        }
    )
    assert failed["stop"]["kind"] == "optimizer_failure", failed["stop"]
    assert failed["stop"]["budget_exhausted"] is not True
    assert failed["limits"]["script_defaults"]["steps"] == 50
    assert failed["limits"]["script_defaults"]["ml_steps"] == 250
    assert failed["limits"]["effective"]["steps"] == 400
    assert failed["limits"]["effective"]["ml_steps"] == 400
    assert "launch_public_gp_cell.sh catlearn" in failed["limits"]["argv_matches"]
    assert "launch_mlneb_smoke.sh" not in failed["limits"]["argv_matches"]
    assert failed["calls"] == 163

    native = _load_apply(
        {
            "engine": "dlfind_gprts",
            "iopt": 102,
            "calls": 12,
            "ok": False,
            "native_ok": True,
            "calls_validation": 0,
            "validation": {"meets_fmax": False, "fmax": 76.0},
        }
    )
    assert native["stop"]["kind"] == "native_converged", native["stop"]
    assert native["stop"]["budget_exhausted"] is False
    assert native["limits"]["effective"]["maxcycle"] == 400
    assert native["limits"]["effective"]["maxene"] == 100000
    assert "launch_public_gp_cell.sh dlfind-gprmep" in native["limits"]["argv_matches"]

    dead = _load_apply(
        {
            "engine": "dlfind_gprts",
            "iopt": 101,
            "calls": None,
            "ok": False,
            "native_ok": False,
            "find_x_status": 2,
        }
    )
    assert dead["stop"]["kind"] == "optimizer_failure", dead["stop"]
    assert dead["stop"]["kind"] != "evaluation_cap"
    assert dead["calls"] is None
    assert "stays null" in dead["stop"]["reason"]

    cholesky = _load_apply(
        {
            "engine": "dlfind_gprts",
            "iopt": 101,
            "calls": 299,
            "ok": False,
            "native_ok": False,
            "find_x_status": 1,
        }
    )
    assert cholesky["stop"]["kind"] == "optimizer_failure", cholesky["stop"]
    assert cholesky["stop"]["budget_exhausted"] is False
    assert "299" in cholesky["stop"]["reason"]
    assert "stays null" not in cholesky["stop"]["reason"]
    assert cholesky["calls"] == 299

    wall = _load_apply(
        {
            "engine": "matersim_gpr_calculator",
            "steps": 400,
            "wall_s": 2700,
            "n_images": 8,
            "nsteps": 401,
            "library_converged": False,
            "error": "timeout 2700s",
            "calls": 10,
            "ok": False,
        }
    )
    assert wall["stop"]["kind"] == "wall", wall["stop"]

    early = _load_apply(
        {
            "engine": "dtu_catlearn_mlneb",
            "api": "catlearn.optimize.mlneb.MLNEB",
            "steps": 400,
            "ml_steps": 400,
            "wall_s": 2700,
            "n_images": 8,
            "acquisition_steps": 400,
            "library_converged": False,
            "error": None,
            "calls": 80,
            "ok": False,
            "validation": {"meets_fmax": False},
        }
    )
    assert early["stop"]["kind"] == "evaluation_cap", early["stop"]
    print("ok caps")


def check_saved() -> None:
    root = Path(os.environ.get(
        "PUBLIC_GP_OUT",
        str(ROOT.parents[2] / "umaRuns/results/baselines/public_gp"),
    ))
    if not root.is_dir():
        print("skip saved json")
        return
    expected = {
        "gpr-calculator/01_hcn.json": "evaluation_cap",
        "gpr-calculator/11_trans_butadiene.json": "criterion_miss",
        "catlearn/01_hcn.json": "optimizer_failure",
        "dlfind-gprmep/uma_iopt102_01_hcn.json": "native_converged",
        "dlfind-gprts/uma_iopt101_01_hcn.json": "optimizer_failure",
        "gpatom-neb/01_hcn.json": "optimizer_failure",
        "gpatom-aidts/01_hcn.json": "optimizer_failure",
        "01_hcn.json": "preflight",
    }
    for name, kind in expected.items():
        path = root / name
        rec = json.loads(path.read_text())
        calls = rec.get("calls")
        stamped = _load_apply(rec)
        assert stamped["stop"]["kind"] == kind, (name, stamped["stop"])
        assert stamped.get("calls") == calls, name
        print("ok saved", name, kind)


def main() -> int:
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        for script in SCRIPTS:
            check(script, tmp)
        check_parser(tmp)
    check_caps()
    check_saved()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
