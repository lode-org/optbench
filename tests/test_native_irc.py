"""One intrinsic reaction coordinate branch is a recorded OptBench cell."""

from __future__ import annotations

import json
from pathlib import Path

from optbench.campaign import load_template
from optbench.engines.recorded.campaign import protocol_of, result_fields, run

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = "recorded/native-irc"


def test_the_template_states_the_branch_protocol():
    template = load_template(ROOT, TEMPLATE)
    block = protocol_of(template)
    assert template["engine"] == "recorded-native-boards"
    assert block["campaign"] == "native-irc"
    assert block["driver"] == "analysis/run_native_irc.py"
    assert block["wall_s"] == 7200
    assert block["force_stop_eV_A"] == 0.0514221
    assert block["threads"] == 1
    assert block["pin_threads"] is False
    assert block["seeds"] == [0]
    assert block["start_displacement_A"] == 0.0
    assert block["options"]["--dx"] == 0.1
    assert block["options"]["--max-steps"] == 500
    assert block["options"]["--force-tolerance"] == 0.0514221
    fields = result_fields(template)
    assert fields["force_calls"] == ["oracle_calls"]
    assert fields["max_force"] == ["max_force_eV_per_A"]
    driver = ROOT / "optbench/engines/recorded/vendor/analysis/run_native_irc.py"
    text = driver.read_text(encoding="utf-8")
    assert "trace_branch" in text
    import ast
    tracer = driver.parents[1] / "h2h/string_panel/native_certificate.py"
    tree = ast.parse(tracer.read_text(encoding="utf-8"))
    function = next(node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == "trace_branch")
    calls = [node.func.attr for node in ast.walk(function)
             if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)]
    assert calls.count("rgsaddle_irc_trace") == 1
    assert '"oracle_calls"' in text
    assert '"max_force_eV_per_A"' in text


def test_trace_keeps_the_accepted_measurement_when_the_final_trial_is_rejected(monkeypatch):
    import ctypes as ct
    import importlib.util

    import numpy as np
    import pytest

    path = ROOT / "optbench/engines/recorded/vendor/h2h/string_panel/native_certificate.py"
    spec = importlib.util.spec_from_file_location("recorded_certificate", path)
    certificate = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(certificate)
    version = certificate.Version(2, 85)
    points = np.array([[1.0, 0., 0., 2.0, 0., 0.], [2.0, 0., 0., 3.0, 0., 0.]])
    extra = 0.0

    class Walker:
        @staticmethod
        def rgsaddle_irc_create(*args):
            return 1

        @staticmethod
        def rgsaddle_irc_free(session):
            assert session == 1

        @staticmethod
        def rgsaddle_irc_trace(session, surface, user, steps, visit, observer):
            energies = np.empty(2)
            gradients = np.empty_like(points)
            pointer = ct.POINTER(ct.c_double)
            request = certificate.SurfaceRequest(
                version, 0, 2, 2, *(a.ctypes.data_as(pointer) for a in (points, energies, gradients)))
            assert surface(user, ct.byref(request)) == 0
            report = certificate.Report(version=version, status=1, evaluations=2, max_force=2.)
            return visit(observer, 2, points[0].ctypes.data_as(pointer), energies[0] + extra, ct.byref(report))

    monkeypatch.setattr(certificate, "_library", lambda _: (Walker(), 2, 85))

    def trace():
        return certificate.trace_branch(
            lambda x: (0.5 * float(np.sum(x * x)), x),
            np.zeros((2, 3)), np.ones(2), np.ones(6), Path("librgsaddle.so"))

    branch = trace()
    assert branch["terminal_oracle_call"] == 1
    assert branch["oracle_calls"] == 2
    assert branch["energy_eV"] == 2.5
    assert np.array(branch["forces_eV_per_A"]).tobytes() == (-points[0]).tobytes()
    extra = 1.
    with pytest.raises(RuntimeError, match="no matching surface measurement"):
        trace()


def test_a_branch_states_its_calls_and_its_force(tmp_path: Path, monkeypatch):
    from optbench.engines.recorded import campaign

    template = load_template(ROOT, TEMPLATE)
    vendor = tmp_path / "vendor"
    driver = vendor / template["recorded"]["driver"]
    driver.parent.mkdir(parents=True)
    driver.write_text(
        "import json, sys\n"
        "from pathlib import Path\n"
        "output = Path(sys.argv[sys.argv.index('--output') + 1])\n"
        "output.write_text(json.dumps({\n"
        "    'oracle_calls': 17,\n"
        "    'max_force_eV_per_A': 0.004,\n"
        "    'converged': True,\n"
        "}) + chr(10))\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(campaign, "VENDOR", vendor)
    native = tmp_path / "forward.irc.json"
    cell = tmp_path / "cell.json"
    cell.write_text(json.dumps({
        "campaign": "native-irc",
        "argv": ["--request", "request.json", "--output", str(native), "--direction", "0"],
        "native_output": str(native),
    }))
    benchmark = tmp_path / "benchmark.dat"
    summary = run(ROOT, template["problems"][0], template["id"], output=benchmark, cell=cell)
    start = json.loads(benchmark.with_suffix(".starts.jsonl").read_text(encoding="utf-8"))
    assert summary["nfailed"] == 0
    assert start["success"] is True
    assert start["force_calls"] == 17
    assert start["force_calls_stated"] is True
    assert start["force_norm"] == 0.004
    assert "force_calls_spent 17\n" in benchmark.read_text(encoding="utf-8")


def test_a_branch_without_a_count_leaves_the_spent_line_unstated(tmp_path: Path, monkeypatch):
    from optbench.engines.recorded import campaign

    template = load_template(ROOT, TEMPLATE)
    vendor = tmp_path / "vendor"
    driver = vendor / template["recorded"]["driver"]
    driver.parent.mkdir(parents=True)
    driver.write_text(
        "import json, sys\n"
        "from pathlib import Path\n"
        "output = Path(sys.argv[sys.argv.index('--output') + 1])\n"
        "output.write_text(json.dumps({'converged': True}) + chr(10))\n",
        encoding="utf-8",
    )
    monkeypatch.setattr(campaign, "VENDOR", vendor)
    native = tmp_path / "forward.irc.json"
    cell = tmp_path / "cell.json"
    cell.write_text(json.dumps({
        "campaign": "native-irc",
        "argv": ["--output", str(native)],
        "native_output": str(native),
    }))
    benchmark = tmp_path / "benchmark.dat"
    summary = run(ROOT, template["problems"][0], template["id"], output=benchmark, cell=cell)
    start = json.loads(benchmark.with_suffix(".starts.jsonl").read_text(encoding="utf-8"))
    text = benchmark.read_text(encoding="utf-8")
    assert summary["force_calls_spent"] is None
    assert start["force_calls"] is None
    assert start["force_calls_stated"] is False
    assert "force_calls_spent" not in text


def test_the_kept_driver_starts_without_a_campaign_root(tmp_path: Path):
    import subprocess
    import sys

    from optbench.engines.recorded.campaign import launch_root

    template = load_template(ROOT, TEMPLATE)
    tree = launch_root(tmp_path / "work", None)
    assert not any(path.is_symlink() for path in tree.rglob("*"))
    driver = tree / protocol_of(template)["driver"]
    tracer = driver.parent / "validate_native_connectivity.py"
    kept = ROOT / "optbench/engines/recorded/vendor/analysis/validate_native_connectivity.py"
    assert tracer.read_bytes() == kept.read_bytes()
    done = subprocess.run(
        [sys.executable, "-I", str(driver), "--help"],
        cwd=tree,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert done.returncode == 0, done.stderr
    assert "--request" in done.stdout


def test_the_kept_driver_opens_the_library_its_request_names(tmp_path: Path):
    """A branch opens the library the request names, with no GPR_SOURCE_ROOT."""
    import os
    import subprocess
    import sys

    from optbench.engines.recorded.campaign import launch_root

    template = load_template(ROOT, TEMPLATE)
    tree = launch_root(tmp_path / "work", None)
    driver = tree / protocol_of(template)["driver"]
    library = tmp_path / "librgsaddle.so"
    source = tmp_path / "source"
    request = tmp_path / "request.json"
    request.write_text(json.dumps({
        "surface": "well",
        "direction": 0,
        "dx": 0.1,
        "force_tolerance": 0.0514221,
        "max_steps": 2,
        "positions_A": [[0.0, 0.0, 0.0], [0.7, 0.0, 0.0]],
        "masses_amu": [1.0, 1.0],
        "mode_cartesian": [1.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        "library": str(library),
        "source_root": str(source),
    }), encoding="utf-8")
    environment = {key: value for key, value in os.environ.items() if key != "GPR_SOURCE_ROOT"}
    done = subprocess.run(
        [sys.executable, "-I", str(driver), "--request", str(request),
         "--output", str(tmp_path / "branch.json")],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
        env=environment,
    )
    assert done.returncode != 0
    assert str(library) in done.stderr
    assert "cannot open shared object file" in done.stderr
    assert "No module named 'baker_irc_rg'" not in done.stderr


def test_the_kept_certificate_names_apply_constraint():
    """The kept tracer places a branch minimum without the ASE constraint default."""
    import ast

    path = ROOT / "optbench/engines/recorded/vendor/analysis/validate_native_connectivity.py"
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    found = 0
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        func = node.func
        if not isinstance(func, ast.Attribute) or func.attr != "set_positions":
            continue
        found += 1
        flags = {item.arg: item.value for item in node.keywords}
        assert "apply_constraint" in flags, f"{path.name}:{node.lineno}"
        assert isinstance(flags["apply_constraint"], ast.Constant)
        assert flags["apply_constraint"].value is False
    assert found == 4
