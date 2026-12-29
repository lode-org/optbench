"""Behaviour checks for the five string-panel drivers.

The search binaries and the string optimizers can be replaced by fakes
here. An environment variable H2H_EMT=1 also runs the real ML-FSM,
freezing-string, and pyGSM drivers on the EMT potential.
"""
from __future__ import annotations

import functools
import importlib
import importlib.util
import json
import os
import runpy
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
os.environ.setdefault("GPR_ENV_TYPES", "/tmp/h2h-types")
Path("/tmp/h2h-types").mkdir(exist_ok=True)

import campaign  # noqa: E402
import check  # noqa: E402
import run_gpridge  # noqa: E402
import run_one  # noqa: E402
import summarize  # noqa: E402

HCN_R = Path("/src/panel/endpoints/baker/01_hcn/reactant.con")
HCN_P = Path("/src/panel/endpoints/baker/01_hcn/product.con")
HCN_S = Path("/src/panel/saddles/baker__01_hcn.con")
GPRIDGE_SRC = Path("/src/gpridge-src")
CALC_DIR = Path(os.environ.get("GPR_CALC_DIR", str(GPRIDGE_SRC / "scripts")))


ATOM_IMPORTS = ("ase.calculators.emt", "readcon")
DRIVER_IMPORTS = ATOM_IMPORTS + (
    "mlfsm",
    "mlfsm.cos",
    "mlfsm.geom",
    "mlfsm.opt",
    "geometric",
    "pyGSM",
    "pyGSM.coordinate_systems.primitive_internals",
    "pyGSM.coordinate_systems.slots",
    "pyGSM.coordinate_systems.topology",
    "pyGSM.utilities.elements",
)
PYGSM_IMPORTS = ATOM_IMPORTS + (
    "pyGSM.coordinate_systems.delocalized_coordinates",
    "pyGSM.coordinate_systems.primitive_internals",
    "pyGSM.coordinate_systems.topology",
    "pyGSM.growing_string_methods",
    "pyGSM.level_of_theories.ase",
    "pyGSM.molecule",
    "pyGSM.optimizers.eigenvector_follow",
    "pyGSM.potential_energy_surfaces",
    "pyGSM.utilities.elements",
)


def import_or_skip(name):
    try:
        importlib.import_module(name)
    except ImportError as error:
        absent = error.name or name
        cause = error.__cause__ or error.__context__
        while isinstance(cause, ImportError):
            if cause.name:
                absent = cause.name
            cause = cause.__cause__ or cause.__context__
        raise unittest.SkipTest(f"missing dependencies: {absent} (importing {name})") from error


def needs(files=(), env=(), modules=(), imports=()):
    missing = [str(path) for path in files if not Path(path).is_file()]
    missing += [name for name in env if not os.environ.get(name)]
    missing += [name for name in modules if importlib.util.find_spec(name) is None]
    if missing or not imports:
        return unittest.skipIf(bool(missing), "missing dependencies: " + ", ".join(missing))

    def guard(test):
        @functools.wraps(test)
        def guarded(*args, **kwargs):
            for name in imports:
                import_or_skip(name)
            return test(*args, **kwargs)

        return guarded

    return guard


def hcn_case(system="baker/01_hcn", label="01_hcn", which="baker"):
    return {
        "system": system,
        "set": which,
        "label": label,
        "charge": 0,
        "spin": 1,
        "box": 25.0,
        "task": "omol",
        "model": "uma/baker24_fr/01_hcn.pt2",
        "reactant": str(HCN_R),
        "product": str(HCN_P),
        "panel_saddle": str(HCN_S),
        "panel_energy_eV": -2540.400241009186,
    }


def write_cases(path: Path, rows):
    path.write_text(json.dumps(rows))


class GuardTests(unittest.TestCase):
    def test_a_failed_import_skips_the_guarded_test(self):
        ran = []
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "h2h_guard_present.py").write_text("import h2h_guard_absent\n")
            (root / "h2h_guard_broken.py").write_text("raise ValueError('broken')\n")
            (root / "h2h_guard_fallback.py").write_text(
                "try:\n    import h2h_guard_inner\n"
                "except ImportError:\n    import h2h_guard_outer\n")
            (root / "h2h_guard_chained.py").write_text(
                "try:\n    import h2h_guard_inner\n"
                "except ImportError as error:\n"
                "    raise ImportError('outer', name='h2h_guard_outer') from error\n")
            with mock.patch.object(sys, "path", [tmp, *sys.path]), \
                    mock.patch.dict(sys.modules):
                self.assertIsNotNone(importlib.util.find_spec("h2h_guard_present"))
                test = needs(imports=("h2h_guard_present",))(lambda: ran.append(1))
                with self.assertRaises(unittest.SkipTest) as caught:
                    test()
                self.assertIn("h2h_guard_absent", str(caught.exception))
                self.assertEqual(ran, [])
                for name in ("h2h_guard_fallback", "h2h_guard_chained"):
                    chained = needs(imports=(name,))(lambda: ran.append(1))
                    with self.assertRaises(unittest.SkipTest) as caught:
                        chained()
                    self.assertEqual(
                        str(caught.exception),
                        f"missing dependencies: h2h_guard_inner (importing {name})")
                    self.assertEqual(ran, [])
                broken = needs(imports=("h2h_guard_broken",))(lambda: ran.append(1))
                with self.assertRaises(ValueError):
                    broken()
                self.assertEqual(ran, [])
                needs(imports=("json",))(lambda: ran.append(1))()
                self.assertEqual(ran, [1])


class CheckTests(unittest.TestCase):
    @needs(files=(HCN_R, HCN_P, CALC_DIR / "validate_saddle.py"))
    def test_judge_on_emt(self):
        from ase.calculators.emt import EMT

        reactant = run_one.read_con(str(HCN_R))
        product = run_one.read_con(str(HCN_P))
        case = hcn_case()
        saddle = run_one.prepare(reactant, case)
        saddle.calc = EMT()
        reactant = run_one.prepare(reactant, case)
        product = run_one.prepare(product, case)
        verdict = check.judge(saddle, reactant, product, case)
        self.assertIn("passed", verdict)
        self.assertIsNone(verdict["connectivity"])
        self.assertIsInstance(verdict["n_imag"], int)

        def fake_analyze(atoms, displacement, frequency_tolerance, refinement_evaluator):
            point = np.asarray(atoms.positions, dtype=float)
            refinement_evaluator([point, point])
            return {
                "max_force_eV_per_A": None,
                "n_imaginary": 2,
                "n_unresolved_vibrational_modes": 1,
                "frequencies_cm_inv": [1.0, 2.0],
            }

        with mock.patch.dict(sys.modules, {"validate_saddle": mock.Mock(analyze_saddle=fake_analyze)}):
            forced = check.judge(saddle, reactant, product, case)
        self.assertFalse(forced["passed"])
        self.assertIn("imaginary", forced["error"])
        self.assertIn("unresolved", forced["error"])

        def passing(atoms, displacement, frequency_tolerance, refinement_evaluator):
            return {
                "max_force_eV_per_A": 0.01,
                "n_imaginary": 1,
                "n_unresolved_vibrational_modes": 0,
                "frequencies_cm_inv": [-80.0, 100.0],
            }

        with mock.patch.dict(sys.modules, {"validate_saddle": mock.Mock(analyze_saddle=passing)}):
            ok = check.judge(saddle, reactant, product, case)
        self.assertTrue(ok["passed"])
        self.assertIsNone(ok["error"])


class CampaignTests(unittest.TestCase):
    def setUp(self):
        defaults = {"H2H_PYTHON": sys.executable, "H2H_LIBPATH": "/src/libs"}
        self._saved_env = {key: os.environ.get(key) for key in defaults}
        for key, value in defaults.items():
            if not os.environ.get(key):
                os.environ[key] = value

    def tearDown(self):
        for key, value in self._saved_env.items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value

    def test_done_and_one_and_main(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "out"
            logs = root / "logs"
            work = root / "work"
            cases = root / "cases.json"
            write_cases(cases, [hcn_case()])
            good = out / "mlfsm" / "baker__01_hcn" / "s0.json"
            good.parent.mkdir(parents=True)
            good.write_text(json.dumps({"wall_s": 1.0}))
            empty_wall = out / "mlfsm" / "baker__01_hcn" / "s9.json"
            empty_wall.parent.mkdir(parents=True, exist_ok=True)
            empty_wall.write_text(json.dumps({"wall_s": None}))
            self.assertFalse(campaign.done(empty_wall))
            broken = out / "fsm" / "baker__01_hcn" / "s0.json"
            broken.parent.mkdir(parents=True)
            broken.write_text("{")
            fault = out / "pygsm-de" / "baker__01_hcn" / "s0.json"
            fault.parent.mkdir(parents=True)
            fault.write_text(json.dumps({"wall_s": 1.0, "harness_fault": True}))
            self.assertFalse(campaign.done(out / "missing.json"))
            self.assertTrue(campaign.done(good))
            self.assertFalse(campaign.done(broken))
            self.assertFalse(campaign.done(fault))
            self.assertTrue((str(fault) + ".retried") and Path(str(fault) + ".retried").is_file())
            self.assertTrue(campaign.done(fault))

            seen = []

            def fake_run(cmd, env=None, cwd=None):
                seen.append(env.get("RGSADDLE_LIBRARY"))
                return subprocess.CompletedProcess([], 7)

            with mock.patch.object(campaign, "CASES", cases), \
                    mock.patch.object(campaign, "OUT", out), \
                    mock.patch.object(campaign, "LOGS", logs), \
                    mock.patch.object(campaign, "WORK", work), \
                    mock.patch.object(campaign.subprocess, "run", fake_run):
                os.environ["MODEL_ROOT"] = "/src/payload/data"
                os.environ.pop("RGSADDLE_LIBRARY", None)
                skipped = campaign.one((hcn_case(), "mlfsm", 0))
                self.assertEqual(skipped[-1], "skipped")
                launched = campaign.one((hcn_case(), "gpridge", 1))
                self.assertEqual(launched[-1], 7)
                os.environ["RGSADDLE_LIBRARY"] = "final-library"
                launched = campaign.one((hcn_case(), "fsm", 1))
                self.assertEqual(launched[-1], 7)
                code = campaign.main()
            self.assertEqual(code, 0)
            self.assertIn(
                "/src/runtime/build-native/lib/librgsaddle.so", seen)
            self.assertIn("final-library", seen)
            os.environ.pop("RGSADDLE_LIBRARY", None)

    def test_main_accepts_a_clean_exit_and_the_script_entry(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cases = root / "cases.json"
            write_cases(cases, [hcn_case()])
            out = root / "out"

            def fake_run(cmd, env=None, cwd=None):
                return subprocess.CompletedProcess([], 0)

            with mock.patch.object(campaign, "CASES", cases), \
                    mock.patch.object(campaign, "OUT", out), \
                    mock.patch.object(campaign, "LOGS", root / "logs"), \
                    mock.patch.object(campaign, "WORK", root / "work"), \
                    mock.patch.object(campaign.subprocess, "run", fake_run):
                os.environ["MODEL_ROOT"] = "/src/payload/data"
                self.assertEqual(campaign.main(), 0)
            empty = root / "empty.json"
            empty.write_text("[]\n")
            saved = {key: os.environ.get(key) for key in (
                "H2H_CASES", "H2H_LOGS", "H2H_OUT", "H2H_WORK", "H2H_PYTHON", "H2H_LIBPATH")}
            os.environ.update({
                "H2H_CASES": str(empty),
                "H2H_LOGS": str(root / "logs"),
                "H2H_OUT": str(out),
                "H2H_WORK": str(root / "work"),
                "H2H_PYTHON": sys.executable,
                "H2H_LIBPATH": "/src/libs",
            })
            try:
                with self.assertRaises(SystemExit) as caught:
                    runpy.run_path(str(HERE / "campaign.py"), run_name="__main__")
                self.assertEqual(caught.exception.code, 0)
            finally:
                for key, value in saved.items():
                    if value is None:
                        os.environ.pop(key, None)
                    else:
                        os.environ[key] = value


class SummarizeTests(unittest.TestCase):
    def _row(self, method, seed, converged=True, fault=False):
        return {
            "system": "baker/01_hcn",
            "method": method,
            "code": method,
            "version": "0",
            "seed": seed,
            "converged": converged,
            "force_calls": 4,
            "wall_s": 1.25,
            "saddle_energy": -1.0,
            "delta_E_vs_panel": 0.0,
            "n_imag": 1,
            "error": None if converged else "RuntimeError: boom",
            "growth_calls": 2,
            "refinement_calls": 2,
            "validation_calls": 1,
            "search_wall_s": 1.0,
            "rmsd_A": 0.1,
            "fmax_achieved": 0.01,
            "wall_with_model_load_s": 1.4,
            "wall_without_model_load_s": 1.1,
            "model_load_s": 0.3,
            "omp_num_threads": "1",
            "harness_fault": fault,
            "traceback": None if converged else "RuntimeError: boom\n",
        }

    def test_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "results"
            miss = root / "miss.tsv"
            miss.write_text("cell\tseed\tkind\tcause\nbaker/01_hcn\t0\tband\tsetup\n")
            for method in summarize.METHODS:
                for seed in range(6):
                    dest = out / method / "baker__01_hcn" / f"s{seed}.json"
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    dest.write_text(json.dumps(self._row(method, seed)))
            bad = out / "mlfsm" / "baker__01_hcn" / "s9.json"
            bad.write_text("{")
            fault = out / "mlfsm" / "baker__01_hcn" / "s8.json"
            fault.write_text(json.dumps(self._row("mlfsm", 8, converged=False, fault=True)))
            crash = out / "fsm" / "baker__01_hcn" / "s7.json"
            crash.write_text(json.dumps(self._row("fsm", 7, converged=False)))
            with mock.patch.object(summarize, "OUT", out), \
                    mock.patch.object(summarize, "TABLE", root / "results.csv"), \
                    mock.patch.object(summarize, "SUMMARY", root / "SUMMARY.md"), \
                    mock.patch.object(summarize, "MISS", miss), \
                    mock.patch.object(summarize, "CASES", [hcn_case()]):
                summarize.main()
                text = (root / "SUMMARY.md").read_text()
            self.assertIn("mlfsm", text)
            self.assertIn("harness faults", text)
            self.assertIn("v4 gpridge misses", text)
            self.assertIsNone(summarize.median_iqr([])[0])
            self.assertEqual(summarize.fmt(None, None), "n/a")
            self.assertEqual(summarize.num(None), "n/a")
            self.assertEqual(summarize.percentile([1, 2, 3, 4], 75), 3.25)

    def test_empty_and_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with mock.patch.object(summarize, "OUT", root / "missing"), \
                    mock.patch.object(summarize, "TABLE", root / "results.csv"), \
                    mock.patch.object(summarize, "SUMMARY", root / "SUMMARY.md"), \
                    mock.patch.object(summarize, "MISS", root / "nope.tsv"), \
                    mock.patch.object(summarize, "CASES", []):
                summarize.main()
                text = (root / "SUMMARY.md").read_text()
            self.assertIn("No failures", text)
            with mock.patch.object(summarize, "OUT", root / "empty"), \
                    mock.patch.object(summarize, "TABLE", root / "results2.csv"), \
                    mock.patch.object(summarize, "SUMMARY", root / "SUMMARY2.md"), \
                    mock.patch.object(summarize, "MISS", root / "nope.tsv"), \
                    mock.patch.object(summarize, "CASES", [hcn_case()]):
                summarize.main()
                missing = (root / "SUMMARY2.md").read_text()
            self.assertIn("no result record", missing)

    def test_unmatched_string_and_script_entry(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "results"
            dest = out / "mlfsm" / "baker__01_hcn" / "s0.json"
            dest.parent.mkdir(parents=True)
            dest.write_text(json.dumps(self._row("mlfsm", 0)))
            with mock.patch.object(summarize, "OUT", out), \
                    mock.patch.object(summarize, "TABLE", root / "results.csv"), \
                    mock.patch.object(summarize, "SUMMARY", root / "SUMMARY.md"), \
                    mock.patch.object(summarize, "MISS", root / "nope.tsv"), \
                    mock.patch.object(summarize, "CASES", [hcn_case()]):
                summarize.main()
            cases = root / "cases.json"
            write_cases(cases, [hcn_case()])
            saved = {key: os.environ.get(key) for key in (
                "H2H_CASES", "H2H_OUT", "H2H_TABLE", "H2H_SUMMARY", "H2H_MISS")}
            os.environ.update({
                "H2H_CASES": str(cases),
                "H2H_OUT": str(out),
                "H2H_TABLE": str(root / "table.csv"),
                "H2H_SUMMARY": str(root / "entry.md"),
                "H2H_MISS": str(root / "nope.tsv"),
            })
            try:
                runpy.run_path(str(HERE / "summarize.py"), run_name="__main__")
            finally:
                for key, value in saved.items():
                    if value is None:
                        os.environ.pop(key, None)
                    else:
                        os.environ[key] = value
            self.assertTrue((root / "entry.md").is_file())

    def test_missing_cases_stop_the_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with mock.patch.dict(os.environ, {"H2H_CASES": str(root / "none.json")}), \
                    mock.patch.object(summarize, "OUT", root / "results"), \
                    mock.patch.object(summarize, "TABLE", root / "results.csv"), \
                    mock.patch.object(summarize, "SUMMARY", root / "SUMMARY.md"), \
                    mock.patch.object(summarize, "MISS", root / "nope.tsv"), \
                    mock.patch.object(summarize, "CASES", None):
                with self.assertRaises(FileNotFoundError):
                    summarize.main()
            self.assertFalse((root / "SUMMARY.md").exists())


class GpridgeTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(os.chdir, os.getcwd())

    def test_dimer_params_read_the_repo_toml(self):
        import tomllib

        seen = []
        message = mock.Mock()
        message.write.side_effect = lambda handle: handle.write(b"params")

        def populate(parameters, schema):
            seen.append(parameters)
            return message

        modules = {
            "capnp": mock.Mock(),
            "prepare_petmad_assets": mock.Mock(populate_message_from_toml=populate),
        }
        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(sys, "path", list(sys.path)), \
                mock.patch.dict(sys.modules, modules):
            params = run_gpridge.write_dimer_params(Path(tmp) / "params.bin", 30.0)
            self.assertEqual(params.read_bytes(), b"params")
        source = HERE.parents[1] / "umaRuns/params/paper_c555918f7.toml"
        expected = tomllib.loads(source.read_text())
        expected["cellDimensions"] = [30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0]
        expected["problem"]["finalConvergenceForce"] = 0.0514221
        self.assertEqual(seen, [expected])

    def test_parsers_and_commands(self):
        os.environ.setdefault("GPR_ENV_TYPES", "/tmp/h2h-types")
        Path("/tmp/h2h-types").mkdir(exist_ok=True)
        text = "\n".join([
            "Oracle calls (to convergence): 25",
            "Cartesian validation stencil: calls=4 wall_s=0.25",
            "Elapsed time: 1.5s",
            "Max-energy image index: 2",
            "Converged: yes",
            "Final midpoint coordinates",
            "1.0 2.0 3.0",
            "End of final midpoint coordinates",
            "not a coordinate",
        ])
        parsed = run_gpridge.parse_stage(text)
        self.assertEqual(parsed["calls"], 25)
        self.assertEqual(parsed["image"], 2)
        self.assertTrue(parsed["converged"])
        self.assertEqual(run_gpridge.stencil(text), (4, 0.25))
        search, covered, load = run_gpridge.clock(text, 3.0)
        self.assertAlmostEqual(search, 1.25)
        self.assertAlmostEqual(covered, 1.5)
        dimer = "Elapsed time: 2.0s\nCartesian validation stencil: calls=1 wall_s=0.5\n"
        search, covered, load = run_gpridge.clock(dimer, 4.0)
        self.assertAlmostEqual(search, 2.0)
        self.assertAlmostEqual(covered, 2.5)
        self.assertIsNone(run_gpridge.final_midpoint("no block"))
        point = run_gpridge.final_midpoint(text)
        self.assertEqual(point.shape, (1, 3))
        args = argparse_ns()
        command = run_gpridge.band_command(args, hcn_case())
        self.assertIn("--mmf-handoff-policy", command)
        other = run_gpridge.band_command(args, hcn_case(which="birkholz"))
        self.assertIn("--gp-anneal-stage", other)
        types = args.work / "types"
        types.mkdir()
        (types / "01_hcn.types.dat").write_text("x\n")
        with mock.patch.dict(os.environ, {"GPR_ENV_TYPES": str(types)}):
            typed = run_gpridge.band_command(args, hcn_case())
        self.assertIn("--gp-environment-types", typed)
        params = args.work / "params.bin"
        dimer_cmd = run_gpridge.dimer_command(args, hcn_case(), args.work / "obs", params)
        self.assertIn("--oracle-stencil", dimer_cmd)

    @needs(
        files=(
            HCN_R,
            GPRIDGE_SRC / "scripts" / "prepare_petmad_assets.py",
            GPRIDGE_SRC / "schema" / "gprd_params.capnp",
        ),
        env=("H2H_LIBPATH",),
        modules=("capnp",),
    )
    def test_reactant_cell_and_dimer_params(self):
        args = argparse_ns()
        cell = run_gpridge.reactant_cell(HCN_R, 25.0)
        self.assertEqual(cell, 25.0)
        positive = args.work / "cell.con"
        positive.write_text(HCN_R.read_text().replace("0.000000    0.000000    0.000000", "30.000000   0.000000    0.000000", 1))
        self.assertEqual(run_gpridge.reactant_cell(positive, 25.0), 30.0)
        params = run_gpridge.write_dimer_params(args.work / "params.bin", 30.0)
        self.assertTrue(params.is_file() and params.stat().st_size > 0)
        run_gpridge.prepare_process()

    def test_launch_and_band_readers(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            proc = mock.Mock()
            proc.pid = 4321
            proc.communicate.return_value = ("Oracle calls (to convergence): 4\n", None)
            proc.returncode = 0
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc):
                wall, output, code = run_gpridge.launch(["echo"], work)
            self.assertEqual(code, 0)
            self.assertIn("Oracle", output)
            self.assertGreaterEqual(wall, 0.0)

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                ("partial\n", None),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, output, code = run_gpridge.launch(["echo"], work)
            self.assertEqual(code, 124)
            self.assertIn("exceeded", output)

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                ("Oracle calls (to convergence): 7\nOracle calls (to convergence): 12", None),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, output, code = run_gpridge.launch(["echo"], work)
            self.assertEqual(code, 124)
            self.assertIn("Oracle calls (to convergence): 12", output)
            self.assertEqual(run_gpridge.parse_stage(output)["calls"], 7)
            self.assertEqual(run_gpridge.parse_stage(output.rstrip("\n"))["calls"], 7)
            joined = "\n".join([output, "Cartesian validation stencil: calls=3 wall_s=0.5\n"])
            self.assertEqual(run_gpridge.stencil(joined), (3, 0.5))

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                (
                    "Cartesian validation stencil: calls=4 wall_s=0.25\n"
                    "Cartesian validation stencil: calls=9 wall_s=1.2",
                    None,
                ),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, first_cut, _ = run_gpridge.launch(["echo"], work)
            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                (
                    "Elapsed time: 2.0s\n"
                    "Cartesian validation stencil: calls=3 wall_s=0.5\n"
                    "Cartesian validation stencil: calls=8 wall_s=2.0",
                    None,
                ),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, second_cut, _ = run_gpridge.launch(["echo"], work)
            self.assertEqual(run_gpridge.stencil("\n".join([first_cut, second_cut])), (7, 0.75))
            search, covered, load = run_gpridge.clock(second_cut, 4.0)
            self.assertAlmostEqual(search, 2.0)
            self.assertAlmostEqual(covered, 2.5)
            self.assertAlmostEqual(load, 1.5)

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                ("Final midpoint coordinates (3 atoms):\n0.1 0.2 0.3\n0.4 0.5", None),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, cut_midpoint, _ = run_gpridge.launch(["echo"], work)
            self.assertIsNone(run_gpridge.final_midpoint(cut_midpoint))

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                ("Final midpoint coordinates (3 atoms):\n0.1 0.2 0.3\n0.4 0.5 0.6\n", None),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, open_midpoint, _ = run_gpridge.launch(["echo"], work)
            self.assertIsNone(run_gpridge.final_midpoint(open_midpoint))

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                (
                    "Final midpoint coordinates (1 atoms):\n"
                    "0.1 0.2 0.3\n"
                    "End of final midpoint coordinates\n"
                    "Elapsed time: 1.",
                    None,
                ),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, closed_then_cut, _ = run_gpridge.launch(["echo"], work)
            self.assertEqual(run_gpridge.final_midpoint(closed_then_cut).shape, (1, 3))
            self.assertIsNone(run_gpridge.parse_stage(closed_then_cut)["elapsed"])

            proc.communicate.side_effect = [
                subprocess.TimeoutExpired("x", 1),
                subprocess.TimeoutExpired("x", 1),
                ("later\n", None),
            ]
            with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc), \
                    mock.patch.object(run_gpridge.os, "killpg"):
                _, output, code = run_gpridge.launch(["echo"], work)
            self.assertEqual(code, 124)

            self._check_band_readers(work)

    @needs(imports=("readcon",))
    def test_climbing_positions_refuses_an_empty_band(self):
        with tempfile.TemporaryDirectory() as tmp:
            blank = Path(tmp) / "blank.con"
            blank.write_text("")
            self.assertRaises(RuntimeError, run_gpridge.climbing_positions, blank, None)

    @needs(
        files=(
            HCN_R,
            HCN_P,
            HCN_S,
            GPRIDGE_SRC / "scripts" / "prepare_petmad_assets.py",
            GPRIDGE_SRC / "schema" / "gprd_params.capnp",
        ),
        env=("H2H_LIBPATH",),
        modules=("capnp",),
    )
    def test_main(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            self._run_main(work, "baker", include_connectivity=True)
            self._run_main(work, "birkholz", include_connectivity=False)
            self._run_main(work, "baker", fail="calls")
            self._run_main(work, "baker", fail="harness")
            self._run_main(work, "birkholz", fail="archive")
            self._run_main(work, "birkholz", fail="moved-kernel")
            self._run_main(work, "birkholz", fail="gprd-harness")
            self._run_main(work, "baker", fail="judge")
            self._run_main(work, "baker", fail="no-stencil")
            saved = os.environ.pop("LD_LIBRARY_PATH", None)
            try:
                run_gpridge.prepare_process()
            finally:
                if saved is not None:
                    os.environ["LD_LIBRARY_PATH"] = saved

    def test_cut_dimer_output(self):
        cut = run_gpridge._CUT_TIMEOUT_MARK
        self.assertEqual(run_gpridge.dimer_progress(TORN_DIMER), 5)
        self.assertIsNone(run_gpridge.dimer_progress("oracle_calls=99\n" + cut))
        self.assertEqual(
            run_gpridge.dimer_progress("Final convergence obtained (12 image evaluations)\n"),
            12,
        )
        self.assertIsNone(run_gpridge.parse_stage(CLOSED_DIMER)["calls"])
        self.assertIsNone(run_gpridge.final_midpoint(
            "Final midpoint coordinates (3 atoms):\n"
            "0.1 0.2 0.3\n"
            "mpirun: Forwarding signal 15 to job\n"
        ))
        closed_then_noisy_open = (
            "Final midpoint coordinates (1 atoms):\n"
            "0.1 0.2 0.3\n"
            "End of final midpoint coordinates\n"
            "Final midpoint coordinates (1 atoms):\n"
            "mpirun: Forwarding signal 15 to job\n"
        )
        self.assertEqual(run_gpridge.final_midpoint(closed_then_noisy_open).shape, (1, 3))
        crashed, code = crashed_dimer()
        self.assertEqual(code, -11)
        self.assertIn("Oracle calls (dimer total): 12", crashed)
        self.assertIsNone(run_gpridge.parse_stage(crashed)["calls"])
        self.assertEqual(run_gpridge.dimer_progress(crashed), 5)

    @needs(files=(HCN_R, HCN_P, HCN_S), env=("H2H_LIBPATH",))
    def test_cut_dimer_total_is_a_failed_dimer(self):
        cut = run_gpridge._CUT_TIMEOUT_MARK
        bare = "Oracle calls (dimer total): 12\n" + cut
        finished_zero = "\n".join([
            "Oracle calls (dimer total): 0",
            "Elapsed time: 1.25s",
            "Final midpoint coordinates (3 atoms):",
            "0.1 0.2 0.3",
            "0.4 0.5 0.6",
            "0.7 0.8 0.9",
            "End of final midpoint coordinates",
        ]) + "\n"
        counted = "\n".join([
            "Oracle calls (dimer total): 9",
            "Elapsed time: 1.25s",
            "Final midpoint coordinates (3 atoms):",
            "0.1 0.2 0.3",
            "0.4 0.5 0.6",
            "0.7 0.8 0.9",
            "End of final midpoint coordinates",
            "trailing",
        ]) + "\n" + cut
        calls = {"judge": 0}

        def judging(*args, **kwargs):
            calls["judge"] += 1
            saddle = args[0]
            saddle.calc.atoms = saddle
            return {
                "passed": True,
                "error": None,
                "fmax_achieved": 0.01,
                "n_imag": 1,
                "n_unresolved": 0,
                "connectivity": None,
            }

        class Backend:
            results = {"energy": -1.0, "forces": np.zeros((3, 3))}

            def calculate(self, atoms, properties, system_changes):
                return None

        def stub_params(dest, box):
            dest.write_bytes(b"params")
            return dest

        def run(dimer_body):
            calls["judge"] = 0
            with tempfile.TemporaryDirectory() as tmp:
                work = Path(tmp)
                case = hcn_case(which="birkholz")
                cases = work / "cases.json"
                write_cases(cases, [case])
                out = work / "out.json"

                def fake_launch(command, folder):
                    if "gprd" in command[0]:
                        return 1.0, dimer_body, 124
                    archive = folder / "obs-archive"
                    archive.mkdir(exist_ok=True)
                    (archive / "kernel.txt").write_text("k\n")
                    import h5py
                    positions = [np.zeros((3, 3)), np.ones((3, 3)), np.full((3, 3), 2.0)]
                    with h5py.File(folder / "band.h5", "w") as handle:
                        for index, block in enumerate(positions):
                            handle.create_dataset(f"/converged/{index}/positions", data=block)
                    reactant = Path("/src/panel/endpoints/baker/01_hcn/reactant.con")
                    (folder / "band.con").write_text(reactant.read_text())
                    return 1.25, "\n".join([
                        "Oracle calls (to convergence): 4",
                        "Elapsed time: 1.25s",
                        "Max-energy image index: 1",
                        "Converged: yes",
                    ]), 0

                argv = [
                    "run_gpridge.py",
                    "--cases", str(cases),
                    "--system", case["system"],
                    "--seed", "0",
                    "--out", str(out),
                    "--work", str(work / "job"),
                    "--model-root", "/src/payload/data",
                ]
                with mock.patch.object(sys, "argv", argv), \
                        mock.patch.object(run_gpridge, "launch", side_effect=fake_launch), \
                        mock.patch.object(
                            run_gpridge, "write_dimer_params", side_effect=stub_params), \
                        mock.patch.object(run_gpridge, "make_backend", return_value=Backend()), \
                        mock.patch.dict(sys.modules, {"check": mock.Mock(judge=judging)}):
                    code = run_gpridge.main()
                return code, calls["judge"], json.loads(out.read_text())

        code, judged, record = run(CLOSED_DIMER)
        self.assertEqual(code, 1)
        self.assertEqual(judged, 0)
        self.assertFalse(record["converged"])
        self.assertEqual(record["growth_calls"], 4)
        self.assertEqual(record["refinement_calls"], 5)
        self.assertEqual(record["force_calls"], 9)
        self.assertIn("lower bound", record["error"])
        self.assertIsNone(record["saddle_energy"])

        code, judged, record = run(bare)
        self.assertEqual(code, 1)
        self.assertEqual(judged, 0)
        self.assertFalse(record["converged"])
        self.assertIsNone(record["refinement_calls"])
        self.assertEqual(record["force_calls"], 4)
        self.assertNotIn("lower bound", record["error"])

        code, judged, record = run(TORN_DIMER)
        self.assertEqual(code, 1)
        self.assertEqual(judged, 0)
        self.assertEqual(record["refinement_calls"], 5)
        self.assertEqual(record["force_calls"], 9)

        code, judged, record = run(finished_zero)
        self.assertEqual(code, 0)
        self.assertEqual(judged, 1)
        self.assertTrue(record["converged"])
        self.assertEqual(record["refinement_calls"], 0)
        self.assertEqual(record["force_calls"], 4)
        self.assertIsNone(record["error"])

        code, judged, record = run(counted)
        self.assertEqual(code, 0)
        self.assertEqual(judged, 1)
        self.assertTrue(record["converged"])
        self.assertEqual(record["refinement_calls"], 9)
        self.assertEqual(record["force_calls"], 13)

        open_midpoint_after_total = "\n".join([
            "Oracle calls (dimer total): 9",
            "Final midpoint coordinates (3 atoms):",
            "0.1 0.2 0.3",
            run_gpridge._TIMEOUT_MARK.strip(),
        ]) + "\n"
        code, judged, record = run(open_midpoint_after_total)
        self.assertEqual(code, 1)
        self.assertEqual(judged, 0)
        self.assertFalse(record["converged"])
        self.assertEqual(record["growth_calls"], 4)
        self.assertEqual(record["refinement_calls"], 9)
        self.assertEqual(record["force_calls"], 13)
        self.assertIn("final midpoint", record["error"])
        self.assertIsNone(record["saddle_energy"])

        open_after_total = "\n".join([
            "Oracle calls (dimer total): 9",
            "Final midpoint coordinates (3 atoms):",
            "0.1 0.2 0.3",
            "mpirun: Forwarding signal 15 to job",
            run_gpridge._TIMEOUT_MARK.strip(),
        ]) + "\n"
        code, judged, record = run(open_after_total)
        self.assertEqual(code, 1)
        self.assertEqual(judged, 0)
        self.assertFalse(record["converged"])
        self.assertEqual(record["growth_calls"], 4)
        self.assertEqual(record["refinement_calls"], 9)
        self.assertEqual(record["force_calls"], 13)
        self.assertIn("final midpoint", record["error"])
        self.assertIsNone(record["saddle_energy"])

        crashed, _ = crashed_dimer()
        code, judged, record = run(crashed)
        self.assertEqual(code, 1)
        self.assertEqual(judged, 0)
        self.assertFalse(record["converged"])
        self.assertEqual(record["refinement_calls"], 5)
        self.assertEqual(record["force_calls"], 9)
        self.assertIn("lower bound", record["error"])

    def _run_main(self, work, which, include_connectivity=False, fail=None):
        case = hcn_case(which=which)
        cases = work / f"cases-{which}-{fail}.json"
        write_cases(cases, [case])
        out = work / f"out-{which}-{fail}.json"

        def fake_launch(command, folder):
            if fail == "calls":
                return 0.2, "no count\n", 1
            if fail == "harness":
                return 0.2, "cpp_fused_index_select index out of bounds\n", 1
            if fail == "moved-kernel" and not (folder / "nested" / "kernel.txt").exists():
                nested = folder / "nested"
                nested.mkdir(parents=True, exist_ok=True)
                (nested / "kernel.txt").write_text("k\n")
            if fail == "gprd-harness" and "gprd" in command[0]:
                return 0.2, "aoti_torch status\n", 3
            text = "\n".join([
                "Oracle calls (to convergence): 4" if "gprn" in command[0] or True else "",
                "Oracle calls (dimer total): 9",
                "Elapsed time: 1.25s",
                "Max-energy image index: 1",
                "Converged: yes",
                "Final midpoint coordinates",
                "0.1 0.2 0.3",
                "0.4 0.5 0.6",
                "0.7 0.8 0.9",
                "End of final midpoint coordinates",
            ])
            if fail != "archive" and fail != "moved-kernel":
                archive = folder / "obs-archive"
                archive.mkdir(exist_ok=True)
                (archive / "kernel.txt").write_text("k\n")
            if fail != "no-stencil":
                (folder / "oracle-stencil.json").write_text("{}\n")
            self._write_band(folder)
            if fail == "no-midpoint":
                text = "\n".join(line for line in text.splitlines() if "midpoint" not in line and not line[:1].isdigit())
            return 1.25, text, 0

        def judging(*args, **kwargs):
            saddle = args[0]
            saddle.calc.atoms = saddle
            saddle.calc.calculate(None)
            saddle.calc.calculate(saddle)
            if fail == "judge":
                raise RuntimeError("certificate failed open")
            return verdict

        verdict = {
            "passed": fail is None,
            "error": None if fail is None else "forced",
            "fmax_achieved": 0.01,
            "n_imag": 1,
            "n_unresolved": 0,
            "connectivity": {
                "eon_version": "none",
                "minimizer": "none",
                "forward_steps": 1,
                "reverse_steps": 1,
                "connected_same_endpoints": False,
                "rmsd_forward_reactant": 0.1,
                "rmsd_forward_product": 0.2,
                "rmsd_reverse_reactant": 0.2,
                "rmsd_reverse_product": 0.1,
            } if include_connectivity else None,
            "hessian_step_A": 0.01,
        }

        class Backend:
            results = {"energy": -1.0, "forces": np.zeros((3, 3))}

            def calculate(self, atoms, properties, system_changes):
                return None

        argv = [
            "run_gpridge.py",
            "--cases", str(cases),
            "--system", case["system"],
            "--seed", "0",
            "--out", str(out),
            "--work", str(work / f"job-{which}-{fail}"),
            "--model-root", "/src/payload/data",
        ]
        with mock.patch.object(sys, "argv", argv), \
                mock.patch.object(run_gpridge, "launch", side_effect=fake_launch), \
                mock.patch.object(run_gpridge, "make_backend", return_value=Backend()), \
                mock.patch.dict(sys.modules, {"check": mock.Mock(judge=judging)}):
            code = run_gpridge.main()
        self.assertIn(code, (0, 1))
        self.assertTrue(out.is_file())

    def _write_band(self, folder):
        self._check_band_readers(folder)
        HCN_R.read_text()
        (folder / "band.con").write_text(HCN_R.read_text())
        found = run_gpridge.climbing_positions(folder / "band.con", 0)
        self.assertEqual(found.shape[1], 3)

    def _check_band_readers(self, folder):
        import h5py
        positions = [np.zeros((3, 3)), np.ones((3, 3)), np.full((3, 3), 2.0)]
        with h5py.File(folder / "band.h5", "w") as handle:
            for index, block in enumerate(positions):
                handle.create_dataset(f"/converged/{index}/positions", data=block)
        tangent = run_gpridge.band_tangent(folder / "band.h5", 1)
        self.assertEqual(tangent.shape, (3, 3))
        self.assertRaises(RuntimeError, run_gpridge.band_tangent, folder / "band.h5", 0)
        empty = folder / "empty.h5"
        with h5py.File(empty, "w") as handle:
            handle.create_dataset("/converged/0/positions", data=np.zeros((3, 3)))
            handle.create_dataset("/converged/1/positions", data=np.zeros((3, 3)))
            handle.create_dataset("/converged/2/positions", data=np.zeros((3, 3)))
        self.assertRaises(RuntimeError, run_gpridge.band_tangent, empty, 1)


class RunOneTests(unittest.TestCase):
    def setUp(self):
        self.addCleanup(os.chdir, os.getcwd())

    def test_helpers(self):
        value = run_one.plain({"a": np.int64(2), "b": [np.float64(1.5)]})
        self.assertEqual(value["a"], 2)
        self.assertIsInstance(value["b"][0], float)
        a = np.eye(3)
        b = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])
        self.assertGreater(run_one.kabsch_rmsd(a, b), 0.0)

    @needs(
        files=(HCN_R, HCN_P),
        modules=("pyGSM", "mlfsm", "geometric"),
        imports=DRIVER_IMPORTS,
    )
    def test_main_paths(self):
        code, version = run_one.code_version("mlfsm")
        self.assertEqual(code, "mlfsm")
        code, version = run_one.code_version("pygsm-de")
        self.assertEqual(code, "pyGSM")
        case = hcn_case()
        reactant = run_one.prepare(run_one.read_con(str(HCN_R)), case)
        from ase.calculators.emt import EMT
        counter = run_one.Counting(EMT(), 25.0)
        counter.atoms = reactant
        counter.calculate(None, ["energy", "forces"], [])
        self.assertEqual(counter.growth, 1)
        counter.phase = "refinement"
        counter.calculate(reactant, ["energy", "forces"], [])
        self.assertEqual(counter.refine, 1)
        counter.phase = "validation"
        counter.calculate(reactant, ["energy", "forces"], [])
        self.assertEqual(counter.validation, 1)
        args = mock.Mock(backend="emt", model_root=Path("/src/payload/data"))
        self.assertIsNotNone(run_one.make_backend(args, case, reactant))
        self._main_with_fakes()
        self._driving(reactant, case)
        self._main_errors()
        with tempfile.TemporaryDirectory() as tmp:
            product = run_one.prepare(run_one.read_con(str(HCN_P)), case)
            self._string_edges(reactant, product, Path(tmp))

    def _driving(self, reactant, case):
        product = run_one.prepare(run_one.read_con(str(HCN_P)), case)
        from pyGSM.coordinate_systems.primitive_internals import PrimitiveInternalCoordinates
        from pyGSM.coordinate_systems.topology import Topology
        from pyGSM.utilities.elements import ElementData
        symbols = reactant.get_chemical_symbols()
        table = ElementData()
        elements = [table.from_symbol(symbol) for symbol in symbols]
        topology = Topology.build_topology(xyz=reactant.positions, atoms=elements)
        primitive = PrimitiveInternalCoordinates.from_options(
            xyz=reactant.positions, atoms=elements, topology=topology,
            connect=False, addtr=True, addcart=False)
        coords = run_one.driving_coordinates(reactant, product, elements, primitive)
        self.assertTrue(coords)
        from ase import Atoms
        from pyGSM.coordinate_systems.slots import Angle, Dihedral
        chain = Atoms("HHHH", positions=[[0, 0, 0], [1, 0, 0], [1, 1, 0], [1, 1, 1]])
        elements4 = [table.from_symbol("H") for _ in range(4)]

        class Bag:
            def __init__(self, internals):
                self.Internals = internals

        angled = run_one.driving_coordinates(
            chain, chain, elements4, Bag([object(), Angle(0, 1, 2)]))
        self.assertEqual(angled[0][0], "ANGLE")
        pair = run_one.driving_coordinates(
            chain, chain, elements4, Bag([Angle(0, 1, 2), Angle(1, 2, 3)]))
        self.assertEqual(pair[0][0], "ANGLE")
        twisted = run_one.driving_coordinates(
            chain, chain, elements4, Bag([Dihedral(0, 1, 2, 3)]))
        self.assertEqual(twisted[0][0], "TORSION")
        with self.assertRaises(RuntimeError):
            run_one.driving_coordinates(chain, chain, elements4, Bag([]))

    def _main_with_fakes(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cases = root / "cases.json"
            write_cases(cases, [hcn_case()])
            work = root / "work"
            saddle = run_one.read_con(str(HCN_R))

            def fake_fsm(*args, **kwargs):
                return {"interpolation": "ric"}, saddle

            def fake_py(*args, **kwargs):
                return {"num_nodes": 11, "rtype": 1}, saddle

            verdict = {
                "passed": True,
                "error": None,
                "connectivity": {
                    "eon_version": "n", "minimizer": "n", "forward_steps": 1,
                    "reverse_steps": 1, "connected_same_endpoints": False,
                    "rmsd_forward_reactant": 0.1, "rmsd_forward_product": 0.2,
                    "rmsd_reverse_reactant": 0.3, "rmsd_reverse_product": 0.4,
                },
                "fmax_achieved": 0.01, "n_imag": 1, "n_unresolved": 0,
            }
            for method, runner in (("mlfsm", "run_fsm"), ("fsm", "run_fsm"), ("pygsm-de", "run_pygsm"), ("pygsm-se", "run_pygsm")):
                out = root / f"out-{method}.json"
                argv = [
                    "run_one.py", "--cases", str(cases), "--system", "baker/01_hcn",
                    "--method", method, "--seed", "0", "--out", str(out),
                    "--work", str(work), "--backend", "emt",
                ]
                patches = {
                    "run_fsm": fake_fsm,
                    "run_pygsm": fake_py,
                }
                with mock.patch.object(sys, "argv", argv), \
                        mock.patch.object(run_one, runner, patches[runner]), \
                        mock.patch.dict(sys.modules, {"check": mock.Mock(judge=lambda *a, **k: verdict)}):
                    self.assertEqual(run_one.main(), 0)
            verdict["connectivity"] = None
            out = root / "out-fsm-plain.json"
            argv = [
                "run_one.py", "--cases", str(cases), "--system", "baker/01_hcn",
                "--method", "fsm", "--seed", "0", "--out", str(out),
                "--work", str(work), "--backend", "emt",
            ]
            with mock.patch.object(sys, "argv", argv), \
                    mock.patch.object(run_one, "run_fsm", fake_fsm), \
                    mock.patch.dict(sys.modules, {"check": mock.Mock(judge=lambda *a, **k: verdict)}):
                self.assertEqual(run_one.main(), 0)

    def _main_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            case = hcn_case()
            case["reactant"] = str(root / "missing.con")
            cases = root / "cases.json"
            write_cases(cases, [case])

            def fsm_argv(out):
                return [
                    "run_one.py", "--cases", str(cases), "--system", "baker/01_hcn",
                    "--method", "fsm", "--seed", "1", "--out", str(out),
                    "--work", str(root / "work"), "--backend", "emt",
                ]

            with mock.patch.object(sys, "argv", fsm_argv(root / "out-missing.json")):
                self.assertEqual(run_one.main(), 1)
            case["reactant"] = str(HCN_R)
            write_cases(cases, [case])
            fault = root / "out-read-fault.json"
            with mock.patch.object(sys, "argv", fsm_argv(fault)), \
                    mock.patch.object(run_one, "read_con", side_effect=RuntimeError("cpp_fused_index_select")):
                self.assertEqual(run_one.main(), 1)
            record = json.loads(fault.read_text())
            self.assertTrue(record["harness_fault"])
            write_cases(cases, [hcn_case()])
            during = root / "out-string-fault.json"
            argv = [
                "run_one.py", "--cases", str(cases), "--system", "baker/01_hcn",
                "--method", "mlfsm", "--seed", "2", "--out", str(during),
                "--work", str(root / "work2"), "--backend", "emt",
            ]

            def boom(*args, **kwargs):
                raise RuntimeError("cpp_fused_index_select during the string")

            with mock.patch.object(sys, "argv", argv), \
                    mock.patch.object(run_one, "run_fsm", boom):
                self.assertEqual(run_one.main(), 1)
            record = json.loads(during.read_text())
            self.assertTrue(record["harness_fault"])
            self.assertIsNotNone(record["growth_calls"])

            class FakeUma:
                def __init__(self, *args, **kwargs):
                    self.args = args

            args = mock.Mock(backend="uma", model_root=Path("/src/payload/data"))
            with mock.patch.dict(os.environ, {
                "GPR_CALC_DIR": "/src/gpridge-src/scripts",
                "GPR_UMA_ENGINE": "engine",
                "GPR_UMA_SCHEMA": "schema",
            }), mock.patch.dict(sys.modules, {"rgpot_uma_calculator": mock.Mock(UmaEngineCalculator=FakeUma)}):
                backend = run_one.make_backend(args, hcn_case(), run_one.read_con(str(HCN_R)))
            self.assertIsInstance(backend, FakeUma)

    def _string_edges(self, reactant, product, work):
        import mlfsm.cos
        import mlfsm.opt

        class FakeString:
            def __init__(self, *args, **kwargs):
                self.growing = True
                self.stepsize = 5.0
                self.r_string = [reactant]
                self.p_string = [product]
                self.r_energy = [None]
                self.p_energy = [1.0]

            def grow(self):
                self.growing = False

            def optimize(self, optimizer):
                return None

        folder = work / "edges"
        folder.mkdir()
        counter = run_one.Counting(run_one.make_backend(
            mock.Mock(backend="emt"), hcn_case(), reactant), 25.0)
        with mock.patch.object(mlfsm.cos, "FreezingString", FakeString), \
                mock.patch.object(mlfsm.opt, "CartesianOptimizer", lambda *a, **k: object()), \
                mock.patch.object(run_one, "refine_prfo", lambda guess, counter, folder: guess):
            details, saddle = run_one.run_fsm("fsm", reactant, product, counter, folder)
        self.assertEqual(details["interpolation"], "lst")
        self.assertEqual(len(saddle), 3)

    @needs(files=(HCN_R, HCN_P), modules=("pyGSM",), imports=PYGSM_IMPORTS)
    def test_pygsm_string_without_a_saddle_node(self):
        os.chdir(HERE)
        from ase.calculators.emt import EMT
        from pyGSM.growing_string_methods import DE_GSM

        case = hcn_case()
        reactant = run_one.prepare(run_one.read_con(str(HCN_R)), case)
        product = run_one.prepare(run_one.read_con(str(HCN_P)), case)
        counter = run_one.Counting(EMT(), 25.0)
        real_from = DE_GSM.from_options

        def from_options(*args, **kwargs):
            string = real_from(*args, **kwargs)

            def go_gsm(*_args, **_kwargs):
                string.nodes[string.TSnode] = None

            string.go_gsm = go_gsm
            return string

        with tempfile.TemporaryDirectory() as tmp, \
                mock.patch.object(DE_GSM, "from_options", from_options):
            os.chdir(tmp)
            try:
                with self.assertRaises(RuntimeError) as caught:
                    run_one.run_pygsm(
                        "pygsm-de", reactant, product, counter, case, Path(tmp))
            finally:
                os.chdir(HERE)
        self.assertIn("TS node", str(caught.exception))

    def test_emt_strings(self):
        if os.environ.get("H2H_EMT") != "1":
            return
        os.chdir(HERE)
        from ase.calculators.emt import EMT
        case = hcn_case()
        reactant = run_one.prepare(run_one.read_con(str(HCN_R)), case)
        product = run_one.prepare(run_one.read_con(str(HCN_P)), case)
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            os.chdir(work)
            try:
                self._string_edges(reactant, product, work)
                for method in ("mlfsm", "fsm"):
                    folder = work / method
                    folder.mkdir()
                    counter = run_one.Counting(EMT(), 25.0)
                    details, saddle = run_one.run_fsm(method, reactant, product, counter, folder)
                    self.assertIn("refinement", details)
                    self.assertEqual(len(saddle), 3)
                for method in ("pygsm-de", "pygsm-se"):
                    folder = work / method
                    folder.mkdir()
                    counter = run_one.Counting(EMT(), 25.0)
                    try:
                        details, saddle = run_one.run_pygsm(
                            method, reactant, product, counter, case, folder)
                        self.assertIn("rtype", details)
                        self.assertEqual(len(saddle), 3)
                    except RuntimeError as exc:
                        self.assertIn("TS node", str(exc))
            finally:
                os.chdir(HERE)


TORN_DIMER = "oracle_calls=5\noracle_calls=99\n" + run_gpridge._CUT_TIMEOUT_MARK
CLOSED_DIMER = (
    "Outer relaxation iteration: 2 (oracle_calls=5) pt_obj=0.1\n"
    "Final midpoint coordinates (3 atoms):\n"
    "0.1 0.2 0.3\n0.4 0.5 0.6\n0.7 0.8 0.9\n"
    "End of final midpoint coordinates\n"
    "Oracle calls (dimer total): 12\n"
    + run_gpridge._CUT_TIMEOUT_MARK
)


def crashed_dimer():
    with tempfile.TemporaryDirectory() as tmp:
        proc = mock.Mock()
        proc.pid = 4321
        proc.communicate.return_value = (
            "Outer relaxation iteration: 2 (oracle_calls=5) pt_obj=0.1\n"
            "Oracle calls (dimer total): 12",
            None,
        )
        proc.returncode = -11
        with mock.patch.object(run_gpridge.subprocess, "Popen", return_value=proc):
            _, crashed, code = run_gpridge.launch(["echo"], Path(tmp))
    return crashed, code


def argparse_ns(work=None):
    folder = work or Path(tempfile.mkdtemp())
    folder.mkdir(parents=True, exist_ok=True)
    return mock.Mock(work=folder, model_root=Path("/src/payload/data"))


if __name__ == "__main__":
    unittest.main(verbosity=1)
