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
    assert "rgsaddle_irc_step" in text
    assert '"oracle_calls"' in text
    assert '"max_force_eV_per_A"' in text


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
