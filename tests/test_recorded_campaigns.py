"""Recorded campaigns are OptBench engines with explicit protocols."""

from __future__ import annotations

import json
from pathlib import Path

from optbench.campaign import list_templates, load_template, resolve_problem
from optbench.engines import ENGINES
from optbench.engines.recorded.campaign import (
    VENDOR,
    driver_argv,
    force_calls,
    launch_root,
    protocol_of,
    result_fields,
    run,
    stated_number,
)

ROOT = Path(__file__).resolve().parents[1]
CAMPAIGNS = (
    "string-mlfsm",
    "string-fsm",
    "string-pygsm-de",
    "string-pygsm-se",
    "endpoint-matrix",
    "native-plan",
    "native-cell",
    "public-baselines",
    "classical-baselines",
    "birkholz-dimer",
    "birkholz-band",
    "ase-cineb-baker",
    "ase-cineb-heptamer",
    "hermes-h2h",
    "hermes-h2h-xtb",
    "hermes-h2h-probe",
    "hermes-uma",
    "fsm-guess",
    "slate-thread-scaling",
    "t1x-reference",
    "t1x-search",
    "native-case",
    "native-launch",
    "public-mlneb",
    "public-aenet",
    "public-gpatom-neb",
    "public-gpatom-aidts",
    "public-gpr-calculator",
    "am1-search",
    "binary-search",
    "public-dlfind",
)


def _recorded() -> dict[str, dict]:
    found = {}
    for template in list_templates(ROOT):
        if str(template.get("engine", "")).startswith("recorded-"):
            found[template["recorded"]["campaign"]] = template
    return found


def test_every_recorded_campaign_has_an_engine_and_a_driver():
    found = _recorded()
    assert set(found) == set(CAMPAIGNS)
    for template in found.values():
        assert template["engine"] in ENGINES
        block = protocol_of(template)
        assert (VENDOR / block["driver"]).is_file()
        for problem in template["problems"]:
            assert resolve_problem(ROOT, problem)["id"] == problem


def test_hermes_and_transition1x_are_problems():
    assert resolve_problem(ROOT, "saddle-search/hermes-500")["sample"]["starts"] == 500
    assert resolve_problem(ROOT, "saddle-search/transition1x")["potential"]["kind"] == "uma"


def test_string_panel_keeps_its_recorded_protocol():
    for name, method in (
        ("string-mlfsm", "mlfsm"),
        ("string-fsm", "fsm"),
        ("string-pygsm-de", "pygsm-de"),
        ("string-pygsm-se", "pygsm-se"),
    ):
        template = load_template(ROOT, f"recorded/{name}")
        block = protocol_of(template)
        assert block["wall_s"] == 600
        assert block["force_stop_eV_A"] == 0.0514221
        assert block["start_displacement_A"] == 0.02
        assert block["seeds"] == [0, 1, 2, 3, 4, 5]
        assert block["options"]["--method"] == method


def test_cell_options_win_and_missing_options_are_named():
    block = protocol_of(load_template(ROOT, "recorded/endpoint-matrix"))
    argv = driver_argv(block, {"argv": ["--cell", "c", "--fmax", "0.02"]})
    pairs = list(zip(argv, argv[1:]))
    assert ("--fmax", "0.02") in pairs
    assert ("--fmax", "0.0514221") not in pairs
    assert ("--band-engine", "internal-lbfgs") in pairs
    assert ("--timeout", "2700") in pairs


def test_launch_root_uses_the_optbench_drivers(tmp_path: Path):
    campaign = tmp_path / "campaign"
    (campaign / "scripts").mkdir(parents=True)
    (campaign / "scripts" / "native_cell.py").write_text("campaign copy" + chr(10))
    (campaign / "data").mkdir()
    (campaign / "data" / "input.txt").write_text("data" + chr(10))
    root = launch_root(tmp_path / "work", campaign)
    driver = root / "scripts" / "native_cell.py"
    assert driver.read_bytes() == (VENDOR / "scripts" / "native_cell.py").read_bytes()
    assert (campaign / "scripts" / "native_cell.py").read_text() == "campaign copy" + chr(10)
    assert (root / "data" / "input.txt").read_text() == "data" + chr(10)
    json.dumps({"ok": True})


def test_result_fields_exist_in_the_drivers():
    sources = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in sorted(VENDOR.rglob("*"))
        if path.suffix in (".py", ".sh")
    )
    for template in _recorded().values():
        for paths in result_fields(template).values():
            for path in paths:
                for key in path.split("."):
                    assert f'"{key}"' in sources, (template["id"], path)


def test_a_tolerance_is_not_reported_as_the_force(tmp_path: Path):
    fields = result_fields(load_template(ROOT, "recorded/string-fsm"))
    solved = {"fmax_eV_A": 0.0514221, "fmax_achieved": 0.0093, "force_calls": 95}
    assert stated_number(solved, fields["max_force"]) == 0.0093
    assert force_calls(solved, fields["force_calls"], tmp_path) == 95
    failed = {"fmax_eV_A": 0.0514221, "fmax_achieved": None, "force_calls": 12}
    assert stated_number(failed, fields["max_force"]) is None


def test_nested_and_total_counts_are_read(tmp_path: Path):
    for name, record, count in (
        ("classical-baselines", {"calls": {"total": 60, "search": 41}}, 60),
        ("fsm-guess", {"fsm_wrapper_calls": 70, "total_wrapper_calls": 95}, 95),
        ("birkholz-dimer", {"calls": 30, "band_calls": 50, "total_calls": 80}, 80),
        ("native-case", {"search_calls": None, "validation": {"calls": 19}}, None),
    ):
        fields = result_fields(load_template(ROOT, f"recorded/{name}"))
        assert force_calls(record, fields["force_calls"], tmp_path) == count


def test_a_driver_without_a_count_says_so(tmp_path: Path):
    native = tmp_path / "record.json"
    argv = ["--binary", "/bin/true", "--log", str(tmp_path / "log"), "--record", str(native)]
    cell = tmp_path / "cell.json"
    cell.write_text(
        json.dumps({"campaign": "binary-search", "argv": argv, "native_output": str(native)})
    )
    template = load_template(ROOT, "recorded/binary-search")
    output = tmp_path / "benchmark.dat"
    run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)
    assert "The driver states no force-call count." in output.read_text()
    start = json.loads(output.with_suffix(".starts.jsonl").read_text())
    assert start["success"] is True
    assert start["force_calls_stated"] is False
    assert start["force_norm"] is None
