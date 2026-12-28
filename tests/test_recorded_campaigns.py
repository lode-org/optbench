"""Recorded campaigns are OptBench engines with explicit protocols."""

from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import pytest

from optbench.campaign import list_templates, load_template, resolve_problem
from optbench.engines import ENGINES
from optbench.engines.recorded import campaign
from optbench.v2 import HOST_LABEL_ENV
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
    "native-band-replay",
    "native-irc",
    "reference-refinement",
    "native-replay",
    "native-dimer-refinement",
    "revision-start",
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
    assert start["force_calls"] is None
    assert start["force_calls_stated"] is False
    assert start["force_norm"] is None
    assert "\nforce_calls " not in output.read_text()
    assert json.loads(output.with_suffix(".v2.json").read_text())["score"]["par2_mean"] is None


def _stand_in(tmp_path: Path, monkeypatch, name: str, body: str) -> dict:
    """The template of a campaign whose vendored driver is a small script."""
    template = load_template(ROOT, f"recorded/{name}")
    vendor = tmp_path / "vendor"
    driver = vendor / template["recorded"]["driver"]
    driver.parent.mkdir(parents=True)
    driver.write_text("import json, sys\nfrom pathlib import Path\n" + body)
    monkeypatch.setattr(campaign, "VENDOR", vendor)
    return template


def _start(tmp_path: Path, template: dict, native: Path, argv: list[str]) -> dict:
    name = template["recorded"]["campaign"]
    cell = tmp_path / "cell.json"
    cell.write_text(json.dumps({"campaign": name, "argv": argv, "native_output": str(native)}))
    output = tmp_path / "record" / "benchmark.dat"
    run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)
    return json.loads(output.with_suffix(".starts.jsonl").read_text())


@pytest.mark.parametrize("passed", [True, False])
def test_a_native_board_cell_has_the_verdict_of_its_case(tmp_path: Path, monkeypatch, passed):
    # native_cell.py exits with 0 once the case has any recorded outcome.
    native = tmp_path / "case" / "result.json"
    record = {
        "passed": passed,
        "status": "finished",
        "search_calls": 41,
        "validation": {"max_force_eV_per_A": 0.012},
        "runtime": {"source_revision": "3ddd83b77"},
    }
    body = (
        "native = Path(sys.argv[1])\nnative.parent.mkdir()\n"
        f"native.write_text(json.dumps({record!r}))\n"
    )
    template = _stand_in(tmp_path, monkeypatch, "native-cell", body)
    start = _start(tmp_path, template, native, [str(native)])
    assert start["success"] is passed
    assert start["failure"] == (None if passed else "wrong_stationary")
    assert start["force_calls"] == 41
    assert start["force_norm"] == 0.012
    # The template names the recorded campaign build, not the build of this cell.
    output = tmp_path / "record" / "benchmark.dat"
    assert "The native build is revision 3ddd83b77." in output.read_text()
    assert '"native_revision": "3ddd83b77"' in output.with_suffix(".v2.json").read_text()


@pytest.mark.parametrize("passed", [True, False])
def test_a_reference_refinement_counts_its_search(tmp_path: Path, monkeypatch, passed):
    native = tmp_path / "cell" / "refinement.json"
    record = {
        "converged": passed,
        "search_oracle_calls": 37,
        "total_oracle_calls": 91,
        "validation": {"max_force_eV_per_A": 0.004},
    }
    body = (
        "native = Path(sys.argv[1])\nnative.parent.mkdir()\n"
        f"native.write_text(json.dumps({record!r}))\nsys.exit({0 if passed else 1})\n"
    )
    template = _stand_in(tmp_path, monkeypatch, "reference-refinement", body)
    if passed:
        start = _start(tmp_path, template, native, [str(native)])
    else:
        with pytest.raises(SystemExit) as stopped:
            _start(tmp_path, template, native, [str(native)])
        assert stopped.value.code == 1
        start = json.loads((tmp_path / "record" / "benchmark.starts.jsonl").read_text())
    assert start["success"] is passed
    assert start["failure"] == (None if passed else "wrong_stationary")
    assert start["force_calls"] == 37
    assert start["force_norm"] == 0.004


def _replay(tmp_path: Path, program: str, body: str, *options: str) -> tuple:
    """One native-replay cell. The recorded command is a small shell script."""
    folder = tmp_path / "saddle"
    folder.mkdir()
    native = folder / "record.json"
    argv = ["--program", program, "--log", "search.log", "--record", str(native)]
    argv += [*options, "--", "sh", "-c", body]
    cell = tmp_path / "cell.json"
    cell.write_text(
        json.dumps(
            {
                "campaign": "native-replay",
                "argv": argv,
                "cwd": str(folder),
                "native_output": str(native),
            }
        )
    )
    output = tmp_path / "record" / "benchmark.dat"
    template = load_template(ROOT, "recorded/native-replay")
    code = 0
    try:
        run(ROOT, template["problems"][1], template["id"], output=output, cell=cell)
    except SystemExit as stopped:
        code = stopped.code
    return code, json.loads(output.with_suffix(".starts.jsonl").read_text()), folder


@pytest.mark.parametrize(
    ("program", "line"),
    [("gprd", "Oracle calls (dimer total)"), ("gprn", "Oracle calls (to convergence)")],
)
def test_a_native_replay_states_the_printed_total(tmp_path: Path, program: str, line: str):
    body = f"echo 'oracle_calls=9'; echo 'Converged: yes'; echo '{line}: 117'"
    code, start, folder = _replay(tmp_path, program, body)
    assert code == 0
    assert start["success"] is True
    assert start["force_calls"] == 117
    assert start["panel"] == "double-ended-saddle-search/birkholz-schlegel"
    assert (folder / "search.log").read_text().endswith(f"{line}: 117\n")


def test_a_native_replay_names_the_build_of_its_program(tmp_path: Path):
    build = tmp_path / "build"
    build.mkdir()
    (build / "runtime.json").write_text(json.dumps({"source_revision": "3ddd83b77"}))
    (build / "gprd").write_text("#!/bin/sh\necho 'Converged: yes'\n")
    (build / "gprd").chmod(0o755)
    code, _, folder = _replay(tmp_path, "gprd", str(build / "gprd"))
    assert code == 0
    assert json.loads((folder / "record.json").read_text())["source_revision"] == "3ddd83b77"
    assert "revision 3ddd83b77." in (tmp_path / "record" / "benchmark.dat").read_text()


def test_a_native_replay_without_a_total_states_no_count(tmp_path: Path):
    # A diagnostic library ends the program at the operator it captures.
    code, start, _ = _replay(tmp_path, "gprn", "echo 'oracle_calls=9'; exit 86")
    assert code == 86
    assert start["success"] is False
    assert start["force_calls"] is None
    assert start["force_calls_stated"] is False


def test_a_native_replay_keeps_the_time_of_every_line(tmp_path: Path):
    body = "echo first; sleep 0.3; echo second; echo 'Converged: no'; exit 2"
    code, start, folder = _replay(tmp_path, "gprn", body, "--events", "events.jsonl")
    assert code == 2
    assert start["failure"] == "wrong_stationary"
    events = [json.loads(line) for line in (folder / "events.jsonl").read_text().splitlines()]
    assert [event["line"] for event in events] == ["first", "second", "Converged: no"]
    assert events[1]["seconds"] - events[0]["seconds"] > 0.2
    assert (folder / "search.log").read_text() == "first\nsecond\nConverged: no\n"


def test_a_printed_record_is_kept(tmp_path: Path, monkeypatch):
    native = tmp_path / "launch" / "launch-on.json"
    template = _stand_in(tmp_path, monkeypatch, "native-launch", "print(json.dumps({'job': '7'}))\n")
    start = _start(tmp_path, template, native, [])
    assert json.loads(native.read_text()) == {"job": "7"}
    assert start["success"] is True
    assert start["force_calls_stated"] is False


def test_a_stated_subcommand_flag_is_not_repeated():
    block = protocol_of(load_template(ROOT, "recorded/native-plan"))
    assert driver_argv(block, {"argv": ["--prepare-only", "--repro", "r"]}).count("--prepare-only") == 1
    assert driver_argv(block, {"argv": ["--repro", "r"]})[0] == "--prepare-only"


def test_a_recorded_result_keeps_the_bench_host_label(tmp_path: Path, monkeypatch):
    monkeypatch.setenv(HOST_LABEL_ENV, "workstation-a")
    planted = "vendored-host-name"
    native = tmp_path / "case" / "result.json"
    record = {
        "passed": True,
        "status": "finished",
        "host": planted,
        "hostname": planted,
        "search_calls": 4,
        "validation": {"max_force_eV_per_A": 0.02},
    }
    body = (
        "native = Path(sys.argv[1])\nnative.parent.mkdir()\n"
        f"native.write_text(json.dumps({record!r}))\n"
    )
    template = _stand_in(tmp_path, monkeypatch, "native-cell", body)
    name = template["recorded"]["campaign"]
    cell = tmp_path / "cell.json"
    cell.write_text(
        json.dumps(
            {
                "campaign": name,
                "argv": [str(native)],
                "native_output": str(native),
            }
        )
    )
    output = tmp_path / "record" / "benchmark.dat"
    run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)
    written = (
        output,
        output.with_suffix(".starts.jsonl"),
        output.with_suffix(".v2.json"),
    )
    for path in written:
        assert planted not in path.read_text(encoding="utf-8")
    score = json.loads(output.with_suffix(".v2.json").read_text(encoding="utf-8"))
    assert score["provenance"]["machine"]["node"] == "workstation-a"
    assert planted in native.read_text(encoding="utf-8")


def _binary_cell(tmp_path: Path, argv: list[str], **extra) -> tuple[dict, Path, Path]:
    template = load_template(ROOT, "recorded/binary-search")
    native = tmp_path / "record.json"
    spec = {
        "campaign": "binary-search",
        "argv": argv,
        "native_output": str(native),
        **extra,
    }
    cell = tmp_path / "cell.json"
    cell.write_text(json.dumps(spec), encoding="utf-8")
    return template, cell, tmp_path / "benchmark.dat"


def test_a_stated_cell_timeout_is_the_budget(tmp_path: Path, monkeypatch):
    seen = {}

    def fake(argv, cwd, env, seconds):
        seen["seconds"] = seconds
        return 0, "", "", False

    monkeypatch.setattr(campaign, "run_bounded", fake)
    argv = [
        "--binary", "/bin/true",
        "--log", str(tmp_path / "log"),
        "--record", str(tmp_path / "record.json"),
    ]
    template, cell, output = _binary_cell(tmp_path, argv, timeout_s=2.5)
    run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)
    assert seen["seconds"] == 2.5


def test_an_unstated_timeout_keeps_the_template_wall_and_margin(tmp_path: Path, monkeypatch):
    seen = {}

    def fake(argv, cwd, env, seconds):
        seen["seconds"] = seconds
        return 0, "", "", False

    monkeypatch.setattr(campaign, "run_bounded", fake)
    template = load_template(ROOT, "recorded/binary-search")
    argv = [
        "--binary", "/bin/true",
        "--log", str(tmp_path / "log"),
        "--record", str(tmp_path / "record.json"),
    ]
    _, cell, output = _binary_cell(tmp_path, argv)
    run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)
    wall = float(template["recorded"]["wall_s"])
    margin = float(template["recorded"]["wall_margin_s"])
    assert seen["seconds"] == int(wall + margin)


def test_a_stated_timeout_stops_the_child(tmp_path: Path):
    sleeper = tmp_path / "sleep.py"
    sleeper.write_text("import time\ntime.sleep(8)\n", encoding="utf-8")
    native = tmp_path / "record.json"
    argv = [
        "--binary",
        sys.executable,
        "--log",
        str(tmp_path / "log"),
        "--record",
        str(native),
        "--",
        str(sleeper),
    ]
    template, cell, output = _binary_cell(tmp_path, argv, timeout_s=0.8)
    started = time.monotonic()
    with pytest.raises(SystemExit) as caught:
        run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)
    elapsed = time.monotonic() - started
    assert caught.value.code == 124
    assert elapsed < 5
    start = json.loads(output.with_suffix(".starts.jsonl").read_text(encoding="utf-8"))
    assert start["failure"] == "wall"


@pytest.mark.parametrize("timeout_s", [0, -1, True, "2", float("inf")])
def test_a_recorded_timeout_must_be_a_positive_number(tmp_path: Path, monkeypatch, timeout_s):
    def fake(*args):
        raise AssertionError("the child must not start")

    monkeypatch.setattr(campaign, "run_bounded", fake)
    argv = [
        "--binary", "/bin/true",
        "--log", str(tmp_path / "log"),
        "--record", str(tmp_path / "record.json"),
    ]
    template, cell, output = _binary_cell(tmp_path, argv, timeout_s=timeout_s)
    with pytest.raises(ValueError, match="recorded timeout"):
        run(ROOT, template["problems"][0], template["id"], output=output, cell=cell)


def test_the_stated_command_campaigns_name_their_drivers():
    dimer = protocol_of(load_template(ROOT, "recorded/native-dimer-refinement"))
    revision = protocol_of(load_template(ROOT, "recorded/revision-start"))
    assert dimer["driver"].endswith("recorded_binary.py")
    assert dimer["wall_s"] == 14400
    assert dimer["pin_threads"] is False
    assert revision["driver"].endswith("recorded_gprn_band.py")
    assert revision["wall_s"] == 1800
    assert revision["pin_threads"] is False


def test_a_revision_start_is_labelled_with_the_revision_of_the_caller(tmp_path: Path):
    native = tmp_path / "gprn.record.json"
    cell = tmp_path / "cell.json"
    cell.write_text(
        json.dumps(
            {
                "campaign": "revision-start",
                "argv": ["--gprn", "true", "--log", str(tmp_path / "log"), "--record", str(native)],
                "native_output": str(native),
                "revision": "09ddf9b43",
                "timeout_s": 30,
            }
        )
    )
    output = tmp_path / "benchmark.dat"
    summary = run(ROOT, "neb/Pt-heptamer", "recorded/revision-start", output=output, cell=cell)
    assert summary["successes"] == 1
    text = output.read_text()
    assert "The native build is revision 09ddf9b43." in text
    assert "\ncode gpridge-caller-revision\ncode_version caller\ncommit caller\n" in text
    assert "1.0.0" not in text
    provenance = json.loads(output.with_suffix(".v2.json").read_text())["provenance"]
    assert provenance["parameters"]["native_revision"] == "09ddf9b43"
