"""A recorded band replay is launched and counted by OptBench."""

from __future__ import annotations

import hashlib
import json
import socket
from pathlib import Path

import pytest

from optbench.campaign import run

ROOT = Path(__file__).resolve().parents[1]
TEMPLATE = "recorded/native-band-replay"
PROBLEM = "double-ended-saddle-search/baker-chan"


def _gprn(path: Path, body: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    path.chmod(0o755)
    return path


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _cell(folder: Path, argv: list[str], output: Path, **extra) -> Path:
    spec = {
        "campaign": "native-band-replay",
        "argv": argv,
        "native_output": str(output),
        "cwd": str(output),
        "timeout_s": 30,
        "outer_iterations": 4,
    }
    spec.update(extra)
    path = folder / "cell.json"
    path.write_text(json.dumps(spec), encoding="utf-8")
    return path


def _start(output: Path) -> dict:
    return json.loads(output.with_suffix(".starts.jsonl").read_text(encoding="utf-8"))


def _provenance(output: Path) -> dict:
    return json.loads(output.with_suffix(".v2.json").read_text(encoding="utf-8"))["provenance"]


def test_optbench_launches_gprn_and_counts_the_oracle_calls(tmp_path: Path, monkeypatch):
    monkeypatch.setenv("BENCH_HOST_LABEL", "bench-s5")
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    reactant = tmp_path / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program = _gprn(
        tmp_path / "runtime" / "gprn",
        "#!/bin/sh\necho 'Oracle calls (to convergence): 7'\ntouch history.con band.h5\n",
    )
    argv = [
        str(program),
        "--reactant",
        str(reactant),
        "--max-iterations",
        "4",
        "--converged-force",
        "0.1",
        "--nimages",
        "18",
    ]
    cell = _cell(
        tmp_path,
        argv,
        output_dir,
        input_sha256={str(reactant): _digest(reactant)},
    )
    benchmark = tmp_path / "benchmark.dat"
    summary = run(
        ROOT, PROBLEM, TEMPLATE, output=benchmark, workers=1, cell=cell, reaction="11_grignard"
    )
    start = _start(benchmark)
    launched = json.loads((output_dir / "gprn.argv.json").read_text(encoding="utf-8"))
    provenance = _provenance(benchmark)
    assert summary["successes"] == 1
    assert start["force_calls"] == 7
    assert start["force_calls_stated"] is True
    assert start["success"] is True
    assert start["history_written"] is True
    assert start["source_unchanged"] is True
    assert start["outer_iterations"] == 4
    assert start["returncode"] == 0
    assert launched == argv
    assert ("--converged-force", "0.1") in list(zip(launched, launched[1:]))
    assert provenance["machine"]["node"] == "bench-s5"
    assert provenance["machine"]["node"] != socket.gethostname()
    assert provenance["parameters"]["program_sha256"] == _digest(program)
    assert provenance["parameters"]["timeout_s"] == 30
    written = (
        benchmark,
        benchmark.with_suffix(".starts.jsonl"),
        benchmark.with_suffix(".v2.json"),
    )
    for path in written:
        assert "gethostname" not in path.read_text(encoding="utf-8")


def test_the_stated_outer_step_limit_is_not_replaced_or_ignored(tmp_path: Path):
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    program = _gprn(tmp_path / "runtime" / "gprn", "#!/bin/sh\necho launched > started\n")
    argv = [str(program), "--max-iterations", "9", "--reactant", "kept.con"]
    cell = _cell(tmp_path, argv, output_dir, outer_iterations=4)
    with pytest.raises(ValueError, match="outer-step limit"):
        run(ROOT, PROBLEM, TEMPLATE, output=tmp_path / "benchmark.dat", cell=cell)
    assert not (tmp_path / "benchmark.dat").exists()
    assert not (output_dir / "started").exists()


def test_the_timeout_is_the_optbench_budget(tmp_path: Path, monkeypatch):
    monkeypatch.delenv("BENCH_HOST_LABEL", raising=False)
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    program = _gprn(tmp_path / "runtime" / "gprn", "#!/bin/sh\nsleep 30\n")
    argv = [str(program), "--max-iterations", "4"]
    cell = _cell(tmp_path, argv, output_dir, timeout_s=0.5)
    benchmark = tmp_path / "benchmark.dat"
    with pytest.raises(SystemExit) as caught:
        run(ROOT, PROBLEM, TEMPLATE, output=benchmark, cell=cell)
    start = _start(benchmark)
    assert caught.value.code == 124
    assert start["success"] is False
    assert start["failure"] == "wall"
    assert start["returncode"] == 124
    assert start["force_calls"] is None
    assert start["force_calls_stated"] is False
    starts = benchmark.with_suffix(".starts.jsonl").read_text(encoding="utf-8")
    assert '"force_calls": 0' not in starts
    assert start["wall_s"] < 8
    assert _provenance(benchmark)["machine"]["node"] == "unspecified"
    assert _provenance(benchmark)["parameters"]["timeout_s"] == 0.5
    score = json.loads(benchmark.with_suffix(".v2.json").read_text(encoding="utf-8"))["score"]
    assert score["par2_mean"] is None
    assert score["n_wall"] == score["nfailed"] == score["n"] == score["n_unscored"] == 1


def test_a_changed_recorded_input_is_not_accepted(tmp_path: Path):
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    reactant = tmp_path / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program = _gprn(
        tmp_path / "runtime" / "gprn",
        "#!/bin/sh\n"
        "prev=\n"
        "for arg in \"$@\"; do\n"
        "  if [ \"$prev\" = \"--reactant\" ]; then printf x >> \"$arg\"; fi\n"
        "  prev=$arg\n"
        "done\n"
        "echo 'Oracle calls (to convergence): 7'\n"
        "touch history.con band.h5\n",
    )
    argv = [str(program), "--reactant", str(reactant), "--max-iterations", "4"]
    cell = _cell(
        tmp_path,
        argv,
        output_dir,
        input_sha256={str(reactant): _digest(reactant)},
    )
    benchmark = tmp_path / "benchmark.dat"
    with pytest.raises(SystemExit) as caught:
        run(ROOT, PROBLEM, TEMPLATE, output=benchmark, cell=cell)
    start = _start(benchmark)
    assert caught.value.code == 1
    assert start["force_calls"] == 7
    assert start["source_unchanged"] is False
    assert start["success"] is False
    assert start["stop_reason"] == "a recorded input changed"


def test_a_missing_gprn_is_still_recorded(tmp_path: Path):
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    missing = tmp_path / "runtime" / "gprn"
    cell = _cell(tmp_path, [str(missing), "--max-iterations", "4"], output_dir)
    benchmark = tmp_path / "benchmark.dat"
    with pytest.raises(SystemExit) as caught:
        run(ROOT, PROBLEM, TEMPLATE, output=benchmark, cell=cell)
    start = _start(benchmark)
    assert caught.value.code == 127
    assert start["success"] is False
    assert start["failure"] == "crash"
    assert start["force_calls"] is None
    assert start["force_calls_stated"] is False
    starts = benchmark.with_suffix(".starts.jsonl").read_text(encoding="utf-8")
    assert '"force_calls": 0' not in starts
    assert benchmark.with_suffix(".v2.json").is_file()


def test_a_band_stopped_at_the_outer_limit_is_not_a_success(tmp_path: Path):
    program = _gprn(
        tmp_path / "runtime" / "gprn",
        "#!/bin/sh\necho 'Oracle calls (to convergence): 22'\ntouch history.con band.h5\nexit 2\n",
    )
    cell = _cell(tmp_path, [str(program), "--max-iterations", "4"], tmp_path / "replay")
    benchmark = tmp_path / "benchmark.dat"
    summary = run(ROOT, PROBLEM, TEMPLATE, output=benchmark, cell=cell)
    start = _start(benchmark)
    assert summary["nfailed"] == 1
    assert start["success"] is start["converged"] is False
    assert start["failure"] == "wrong_stationary"
    assert start["returncode"] == 2
    assert start["force_calls"] == 22
    assert start["history_written"] is True


def test_a_missing_oracle_count_is_not_stored_as_zero(tmp_path: Path):
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    program = _gprn(
        tmp_path / "runtime" / "gprn",
        "#!/bin/sh\ntouch history.con band.h5\n",
    )
    cell = _cell(tmp_path, [str(program), "--max-iterations", "4"], output_dir)
    benchmark = tmp_path / "benchmark.dat"
    summary = run(ROOT, PROBLEM, TEMPLATE, output=benchmark, cell=cell)
    start = _start(benchmark)
    text = benchmark.read_text(encoding="utf-8")
    assert summary["successes"] == 1
    assert summary["force_calls"] is None
    assert summary["force_calls_spent"] is None
    assert start["success"] is True
    assert start["force_calls"] is None
    assert start["force_calls_stated"] is False
    starts = benchmark.with_suffix(".starts.jsonl").read_text(encoding="utf-8")
    assert '"force_calls": null' in starts
    assert "\nforce_calls " not in text
    assert "force_calls_spent" not in text


def test_a_program_other_than_gprn_is_refused(tmp_path: Path):
    output_dir = tmp_path / "replay"
    output_dir.mkdir()
    other = _gprn(tmp_path / "runtime" / "gprd", "#!/bin/sh\necho no\n")
    cell = _cell(tmp_path, [str(other), "--max-iterations", "4"], output_dir)
    with pytest.raises(ValueError, match="gprn"):
        run(ROOT, PROBLEM, TEMPLATE, output=tmp_path / "benchmark.dat", cell=cell)
    assert not (output_dir / "gprn.log").exists()
