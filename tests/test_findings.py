"""Archive numbers stay the archived rows. A later file is a finding, not a gate."""

import json
import socket
import subprocess
import time
from pathlib import Path

import pytest

from optbench import findings
from optbench.check import banned_word_errors, held_back_errors, load_oracle
from optbench.findings import campaign_mismatch, findings_errors, load_ledger, row_id
from optbench.problems import load_problem
from optbench.site import problem_html

ROOT = Path(__file__).resolve().parents[1]


def test_findings_follow_the_oracle():
    oracle = load_oracle(ROOT / "oracle" / "entries.jsonl")
    ledger = load_ledger(ROOT / "oracle" / "findings.jsonl")
    assert len(ledger) == len(oracle) == 151
    assert [row_id(row) for row in ledger] == [row_id(row) for row in oracle]
    assert findings_errors(ROOT) == []
    assert not (ROOT / "oracle" / "reproduction.jsonl").exists()
    assert not (ROOT / "docs" / "reproduction.md").exists()
    beside = [row for row in ledger if row.get("beside")]
    assert len(beside) == 86
    text = (ROOT / "docs" / "findings.md").read_text(encoding="utf-8")
    assert "There is no pass/fail window." in text


def test_pele_archive_stop_stays_beside_the_harness_stop():
    ledger = {row_id(row): row for row in load_ledger(ROOT / "oracle" / "findings.jsonl")}
    forward = ledger["tsopt/LJ38/pele_ffd"]
    central = ledger["tsopt/LJ38/pele_cd"]
    island = ledger["tsopt/pt-island/pele"]
    assert forward["beside"]["stop2014_calls"] == 207.51
    assert forward["beside"]["harness_stop_mean"] == 254.48
    assert central["beside"]["stop2014_calls"] == 263.52
    assert central["beside"]["harness_stop_mean"] == 335.06
    assert island["beside"]["stop2014_calls"] == 88.551
    assert "starting set" in forward["finding"]
    assert held_back_errors(ROOT) == []


def test_a_list_that_keeps_templates_off_the_table_is_rejected(tmp_path: Path):
    optbench = tmp_path / "optbench"
    optbench.mkdir()
    (optbench / "board.py").write_text("def holdback(root):\n    return None\n", encoding="utf-8")
    (optbench / "findings.py").write_text('ROWS = [{"hold": ["eon/neb-pt-lbfgs"]}]\n', encoding="utf-8")
    oracle = tmp_path / "oracle"
    oracle.mkdir()
    (oracle / "findings.jsonl").write_text(
        json.dumps({"beside": {"omitted": ["eon-client/neb-pt-lbfgs"]}}) + "\n",
        encoding="utf-8",
    )
    errors = held_back_errors(tmp_path)
    assert any(line.startswith("optbench/board.py") for line in errors)
    assert any(line.startswith("optbench/findings.py") for line in errors)
    assert any("oracle/findings.jsonl" in line for line in errors)


def test_a_doc_row_that_disagrees_with_the_ledger_names_both_values():
    row = {
        "suite": "minimization",
        "problem": "lj38",
        "entry": "ase-lbfgs",
        "values": [{"metric": "force_calls", "archive": 355.0, "harness": 365.0}],
        "failure_counts": {"archive": 1.0, "harness": 42.0},
        "gap": "force_calls 365 vs 355 (2.8%); nfailed 42 vs 1",
        "finding_id": "",
        "finding": "",
    }
    ledger_text = findings.render_markdown([row])
    doc_text = ledger_text.replace("| 365 |", "| 356 |", 1)
    errors = findings.docs_row_errors([row], doc_text)
    assert errors == [
        "docs/findings.md minimization/lj38/ase-lbfgs has "
        "force_calls 355 | 356 | force_calls 365 vs 355 (2.8%); nfailed 42 vs 1 "
        "and the ledger has "
        "force_calls 355 | 365 | force_calls 365 vs 355 (2.8%); nfailed 42 vs 1"
    ]
    assert findings.docs_row_errors([row], ledger_text) == []


def test_a_missing_findings_row_names_the_ledger_value():
    row = {
        "suite": "minimization",
        "problem": "lj38",
        "entry": "ase-lbfgs",
        "values": [{"metric": "force_calls", "archive": 355.0, "harness": 365.0}],
        "failure_counts": {"archive": 1.0, "harness": 42.0},
        "gap": "force_calls 365 vs 355 (2.8%); nfailed 42 vs 1",
        "finding_id": "",
        "finding": "",
    }
    ledger_text = findings.render_markdown([row])
    kept = [
        line
        for line in ledger_text.splitlines()
        if not line.startswith("| lj38/ase-lbfgs |")
    ]
    errors = findings.docs_row_errors([row], "\n".join(kept) + "\n")
    assert errors == [
        "docs/findings.md minimization/lj38/ase-lbfgs has no row and the ledger has "
        "force_calls 355 | 365 | force_calls 365 vs 355 (2.8%); nfailed 42 vs 1"
    ]


def test_a_campaign_file_that_disagrees_is_reported(tmp_path: Path):
    row = {
        "suite": "minimization",
        "problem": "lj38",
        "entry": "eon-lbfgs",
        "beside": {
            "branch": "main",
            "path": "results/campaign/bad.dat",
            "kind": "dat",
        },
        "values": [{"metric": "force_calls", "archive": 181, "harness": 181}],
    }
    campaign = tmp_path / "results" / "campaign"
    campaign.mkdir(parents=True)
    (campaign / "bad.dat").write_text("force_calls 1000\nnfailed 0\n", encoding="utf-8")
    oracle = tmp_path / "oracle"
    oracle.mkdir()
    (oracle / "findings.jsonl").write_text(json.dumps(row) + "\n", encoding="utf-8")
    errors = campaign_mismatch(tmp_path)
    assert errors
    assert any("force_calls" in line and "1000" in line for line in errors)


def test_banned_words_are_rejected(tmp_path: Path):
    docs = tmp_path / "docs"
    docs.mkdir()
    (docs / "note.md").write_text("This is a smoke run.\n", encoding="utf-8")
    errors = banned_word_errors(tmp_path)
    assert any("smoke" in line for line in errors)
    (docs / "note.md").write_text("The archived rows stay in the table.\n", encoding="utf-8")
    assert banned_word_errors(tmp_path) == []
    (tmp_path / "repro-notes").mkdir()
    assert any("repro" in line for line in banned_word_errors(tmp_path))


def test_archive_rows_stay_on_the_archive_table():
    problem = load_problem(ROOT / "problems" / "minimization" / "lj38.toml")
    oracle = load_oracle(ROOT / "oracle" / "entries.jsonl")
    html = problem_html(problem, oracle)
    assert ">eon-cg<" in html
    assert "not reproduced" not in html
    assert "2014 archive" in html


def test_a_branch_without_a_pin_is_a_key_error(tmp_path: Path):
    with pytest.raises(KeyError, match="cells/unpinned"):
        findings.read_campaign(tmp_path, "cells/unpinned", "results/campaign/x.dat")


def test_a_stalled_pin_fetch_names_the_branch_and_lets_go(tmp_path: Path, monkeypatch):
    listener = socket.socket()
    listener.bind(("127.0.0.1", 0))
    listener.listen(1)
    listener.settimeout(30)
    port = listener.getsockname()[1]
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    subprocess.run(
        ["git", "remote", "add", "origin", f"http://127.0.0.1:{port}/optbench.git"],
        cwd=tmp_path,
        check=True,
    )
    monkeypatch.setattr(findings, "PINNED_FETCH_TIMEOUT_SECONDS", 1)
    branch = "cells/softsaddle/ts-reps"
    started = time.monotonic()
    with pytest.raises(RuntimeError) as raised:
        findings.read_campaign(tmp_path, branch, "results/campaign/x.dat")
    assert time.monotonic() - started < 30
    assert branch in str(raised.value)
    assert findings.SHA[branch] in str(raised.value)
    connection, _ = listener.accept()
    connection.settimeout(10)
    while connection.recv(4096):
        pass
    connection.close()
    listener.close()
