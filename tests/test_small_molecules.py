"""Small-molecule saddle rows against the published force tables."""

import csv
import json
from pathlib import Path

import pytest

from optbench import board
from optbench.published import _above_stop

ROOT = Path(__file__).resolve().parents[1]
SINGLET = "tsopt/small-molecules-singlets"
STOP = 0.01


def _published(problem: str, entry: str) -> dict:
    path = ROOT / "oracle" / "published.jsonl"
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        row = json.loads(line)
        if row["suite"] == "tsopt" and row["problem"] == problem and row["entry"] == entry:
            return row
    raise AssertionError(f"missing {problem} {entry}")


def _ranked(problem_id: str, entry: str) -> dict:
    problems = board.load_all(ROOT / "problems")
    problem = problems[problem_id]
    full_n = {problem_id: board.stated_full_n(ROOT, problem)}
    rows = board._archive_rows(ROOT, problems, board._registry(ROOT), full_n)
    row = next(item for item in rows if item["problem"] == problem_id and item["entry"] == entry)
    board._annotate_row(row, problem, board._registry(ROOT))
    return row


def test_only_two_singlet_sella_forces_sit_above_the_stop():
    path = ROOT / "archive" / "published" / "tsopt" / "small-molecules" / "data_sella.csv"
    rows = list(csv.DictReader(path.open(encoding="utf-8")))
    above = [
        (row["mol_id"], float(row["pes_calls"]), float(row["saddle_fmax"]))
        for row in rows
        if row["spin"] == "singlets" and _above_stop(row, STOP)
    ]
    assert above == [("066", 236.0, 1.0032), ("179", 827.0, 6.8156)]
    flagged = [
        row
        for row in rows
        if row["spin"] == "singlets" and row["success"] == "True" and _above_stop(row, STOP)
    ]
    assert len(flagged) == 2


def test_sella_singlet_failures_are_charged_twice_the_cap():
    row = _ranked(SINGLET, "sella")
    cap = 10000
    assert row["n"] == 265
    assert row["nfailed"] == 2
    assert row["published"] == 43
    assert row["min_calls"] == 18
    assert row["_archived_max"] == 136
    assert row["median_calls"] == 39
    assert row["par2_mean"] == pytest.approx(((265 - 2) * 43 + 2 * cap * 2) / 265)
    ledger = _published("small-molecules-singlets", "sella")
    assert ledger["fields"]["nfailed"] == "2"
    assert ledger["fields"]["force_calls"] == "43"
    assert ledger["runs"] == 265
    archived = (
        ROOT
        / "archive"
        / "entries"
        / "tsopt"
        / "small-molecules-singlets"
        / "sella"
        / "benchmark.dat"
    )
    assert archived.read_text(encoding="utf-8") == ledger["text"] + "\n"


def test_the_other_small_molecule_rows_keep_the_source_success_counts():
    expected = {
        ("small-molecules-singlets", "eon-gprd"): ("34", "7", 265),
        ("small-molecules-singlets", "eon-idimer"): ("434", "7", 265),
        ("small-molecules-doublets", "eon-gprd"): ("35", "13", 235),
        ("small-molecules-doublets", "eon-idimer"): ("393", "9", 235),
        ("small-molecules-doublets", "sella"): ("32", "0", 235),
    }
    for (problem, entry), (mean, failed, runs) in expected.items():
        ledger = _published(problem, entry)
        assert ledger["fields"]["force_calls"] == mean
        assert ledger["fields"]["nfailed"] == failed
        assert ledger["runs"] == runs
