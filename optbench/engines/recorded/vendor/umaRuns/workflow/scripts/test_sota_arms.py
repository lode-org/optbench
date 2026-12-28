#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["ase>=3.23", "numpy", "pyyaml", "snakemake"]
# ///
"""Self-check for the baseline arms: config, argument parsing, seed plumbing,
the shared validator's reduction, the Sella start geometry and the workflow's
dry run. Needs no cluster, potential or optimizer package."""
import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile

import numpy as np
import yaml

here = pathlib.Path(__file__).resolve().parent
repo = here.parents[2]
sys.path.insert(0, str(here))

# --- config: arms, kinds, seeds
cfg = yaml.safe_load((repo / "umaRuns/config/baker24_uma.yaml").read_text())
arms = cfg["endpoint_matrix"]["arms"]
assert arms["classical_cineb"]["nebmode"] == "standard" and arms["classical_cineb"]["kind"] == "gp"
for name in ("classical_cineb",):
    assert (arms[name]["ranks"], arms[name]["cpus_per_task"], arms[name]["linalg_threads"]) == (4, 2, 2), name
assert [arms["fsm_ric_s%d" % i]["seed"] for i in (1, 2, 3)] == [1, 2, 3]
assert all(arms["fsm_ric_s%d" % i]["kind"] == "fsm" for i in (1, 2, 3))
assert arms["sella_mid"]["start"] == "midpoint" and arms["sella_mid"]["kind"] == "sella"
assert arms["sella_fsm"]["start"] == "fsm-guess" and arms["sella_fsm"]["guess_arm"] == "fsm_ric_s1"
# every baseline arm requests the cores its torch and BLAS threads use
for cfgfile in ("baker24_uma.yaml", "birkholz_uma.yaml"):
    carms = yaml.safe_load((repo / "umaRuns/config" / cfgfile).read_text())["endpoint_matrix"]["arms"]
    for name, arm in carms.items():
        if arm.get("kind") in ("fsm", "sella", "mlneb", "eon"):
            assert arm["cpus_per_task"] == arm["linalg_threads"] >= 1, (cfgfile, name)
            assert arm["exclusive"] is True, (cfgfile, name)
for name in ("fsm_ric_s1", "sella_mid", "sella_fsm"):
    assert (repo / "umaRuns" / arms[name]["driver"]).is_file(), name

# --- seed: reproducible, distinct per seed, recorded shape
import uma_baker24_fsm_ric as fsm
a, b, c = (fsm.seeded_displacement((5, 3), s) for s in (1, 1, 2))
assert a.shape == (5, 3) and np.array_equal(a, b) and not np.array_equal(a, c)
assert 0.02 < float(np.std(fsm.seeded_displacement((400, 3), 7))) < 0.2

# --- run_matrix_cell: kind choices, seed and validator reach the driver command
import run_matrix_cell as rmc
captured = []


class Done:
    returncode = 1
    stdout = ""
    stderr = "stub"


def fake_run(cmd, **kw):
    captured.append(cmd)
    return Done()


_real_run = subprocess.run
rmc.subprocess.run = fake_run
import ase.io
from ase import Atoms
_real_read = ase.io.read
ase.io.read = lambda *a, **k: Atoms("H2", positions=[[0, 0, 0], [0, 0, 1.0]])
with tempfile.TemporaryDirectory() as td:
    d = pathlib.Path(td)
    (d / "r.con").write_text("x"); (d / "p.con").write_text("x")
    for kind, driver in (("fsm", "fsm.py"), ("sella", "sella.py")):
        out = d / (kind + ".json")
        rc = rmc.main(["--cell", str(d / "irc" / "arm" / "01_hcn"), "--arm", "arm", "--kind", kind,
                       "--driver", driver, "--reactant", str(d / "r.con"), "--product", str(d / "p.con"),
                       "--seed", "3", "--validator-root", str(d), "--start", "midpoint",
                       "--out", str(out)])
        assert rc == 0 and json.loads(out.read_text())["ok"] is False
    fsm_cmd, sella_cmd = captured
    # gp arm on 4 ranks x 2 threads: the GP boards' launch line
    captured.clear()
    for slurm in (False, True):
        os.environ.pop("SLURM_JOB_ID", None)
        if slurm:
            os.environ["SLURM_JOB_ID"] = "1"
        rmc.main(["--cell", str(d / "irc" / "classical_cineb" / "01_hcn"), "--arm", "classical_cineb",
                  "--kind", "gp", "--driver", "gprn", "--reactant", str(d / "r.con"),
                  "--product", str(d / "p.con"), "--mpi-ranks", "4", "--linalg-threads", "2",
                  "--nebmode", "standard", "--out", str(d / "gp.json")])
    os.environ.pop("SLURM_JOB_ID", None)
    mpi_cmd, srun_cmd = captured
    assert mpi_cmd[:3] == ["mpirun", "--np", "4"] and "slot:PE=2" in mpi_cmd, mpi_cmd[:8]
    assert srun_cmd[0] == "srun" and "--ntasks=4" in srun_cmd and "--cpus-per-task=2" in srun_cmd, srun_cmd[:8]
    assert "--hint=nomultithread" in srun_cmd and "--kernel-threads" in srun_cmd
    assert fsm_cmd[fsm_cmd.index("--seed") + 1] == "3"
    assert fsm_cmd[fsm_cmd.index("--validator-root") + 1] == str(d)
    assert sella_cmd[sella_cmd.index("--start") + 1] == "midpoint"

ase.io.read = _real_read
subprocess.run = _real_run

# --- validator reduction and loading
import validate_baseline_saddle as vbs
rep = {"is_first_order_saddle": True, "max_force_eV_per_A": 0.03, "n_imaginary": 1,
       "n_unresolved_vibrational_modes": 0, "energy_eV": -1.0}
row = vbs.summarise(rep, 61, 0.0514221, "abc")
assert row["val_accepted"] and row["validation_calls"] == 61 and row["val_displacement_A"] == 0.01
assert not vbs.summarise({**rep, "max_force_eV_per_A": 0.06}, 1, 0.0514221, "x")["val_accepted"]
assert not vbs.summarise({**rep, "is_first_order_saddle": False}, 1, 0.0514221, "x")["val_accepted"]
with tempfile.TemporaryDirectory() as td:
    root = pathlib.Path(td)
    (root / "scripts").mkdir()
    (root / "scripts/validate_saddle.py").write_text("def analyze_saddle(a, d, f):\n    return {}\n")
    fn, digest = vbs.load_validator(root)
    assert callable(fn) and len(digest) == 64
try:
    vbs.load_validator("/nonexistent")
except FileNotFoundError:
    pass
else:
    raise AssertionError("missing validator must raise")

# --- sella start geometry
import run_sella_cell as rsc
r = Atoms("H2", positions=[[0, 0, 0], [0, 0, 1.0]])
p = Atoms("H2", positions=[[0, 0, 0], [0, 0, 3.0]])
mid, seed_calls = rsc.start_geometry(r, p, "midpoint", None)
assert seed_calls == 0 and abs(mid.positions[1, 2] - 2.0) < 1e-12
with tempfile.TemporaryDirectory() as td:
    from ase.io import write
    write(pathlib.Path(td) / "fsm_guess.xyz", p)
    (pathlib.Path(td) / "summary.json").write_text(json.dumps({"fsm_wrapper_calls": 77}))
    g, seed_calls = rsc.start_geometry(r, p, "fsm-guess", td)
    assert seed_calls == 77 and abs(g.positions[1, 2] - 3.0) < 1e-9
try:
    rsc.parse_args(["--reactant", "a", "--product", "b", "--cell", "c", "--start", "fsm-guess"])
except SystemExit:
    pass
else:
    raise AssertionError("fsm-guess without a guess cell must be refused")

# --- the workflow lists the campaign: 168 Baker cells and 100 Birkholz cells
import re
umaruns = repo / "umaRuns"
total = 0
for cfgname, expected in (("baker24_uma.yaml", {"matrix_tier_classical": 48, "matrix_tier_eon": 72, "matrix_tier_fsm": 72,
                                               "matrix_tier_sella": 48}),
                          ("birkholz_uma.yaml", {"matrix_tier_eon": 40, "matrix_tier_fsm": 60, "matrix_tier_sella": 40})):
    run = subprocess.run([os.environ.get("SNAKEMAKE_PYTHON", sys.executable), "-m", "snakemake", "-n", "sota_baselines_all",
                          "--configfile", "config/" + cfgname],
                         cwd=umaruns, capture_output=True, text=True)
    assert run.returncode == 0, run.stderr[-400:]
    stats = dict(re.findall(r"^(matrix_\w+)\s+(\d+)$", run.stdout + run.stderr, re.M))
    for rule, n in expected.items():
        assert int(stats[rule]) == n, (cfgname, rule, stats)
    assert "matrix_one" not in stats, stats
    if cfgname.startswith("baker"):
        assert (run.stdout + run.stderr).count("tasks=4, cpus_per_task=2") == 24
    total += sum(expected.values())
assert total == 380, total
# the baselines run under the runtime prefix with the packaged engine, not a compiler-needing calculator
fix = subprocess.run([os.environ.get("SNAKEMAKE_PYTHON", sys.executable), "-m", "snakemake", "-n", "-p", "sota_baselines_all",
                      "--configfile", "config/baker24_uma.yaml", "config/sota_two_cells.yaml"],
                     cwd=umaruns, capture_output=True, text=True)
assert fix.returncode == 0, fix.stderr[-400:]
cmds = [l for l in fix.stdout.splitlines() if l.startswith("Shell command:")]
fsm_cmd = next(c for c in cmds if "--arm fsm_ric_s1 " in c and "01_hcn" in c)
assert "/opt/prefix/bin/python workflow/scripts/run_matrix_cell.py" in fsm_cmd
assert "GPR_NATIVE_SOURCE=/opt/source GPR_NATIVE_BUILD=/opt/build" in fsm_cmd
assert "--validator-root /opt/source" in fsm_cmd and "--box 25.0" in fsm_cmd and "--model ../data/uma/baker24_fr/01_hcn.pt2" in fsm_cmd
sella_cmd = next(c for c in cmds if "--arm sella_mid " in c and "01_hcn" in c)
assert "pylib-sella" in sella_cmd and "--start midpoint" in sella_cmd
cl_cmd = next(c for c in cmds if "--arm classical_cineb " in c and "01_hcn" in c)
assert "--driver /opt/build/gprn" in cl_cmd and "--mpi-ranks 4" in cl_cmd
# an existing arm still resolves to matrix_one
one = subprocess.run([os.environ.get("SNAKEMAKE_PYTHON", sys.executable), "-m", "snakemake", "-n",
                      "results/baker24_uma/matrix/irc/gp_aie/01_hcn/result.json",
                      "--configfile", "config/baker24_uma.yaml"],
                     cwd=umaruns, capture_output=True, text=True)
assert one.returncode == 0 and re.search(r"^matrix_one\s+1$", one.stdout + one.stderr, re.M), one.stderr[-300:]

print("sota arms self-check passed")
