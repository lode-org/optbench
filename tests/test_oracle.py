import json
from pathlib import Path

from optbench.check import check

ROOT = Path(__file__).resolve().parents[1]


def test_archived_entries_match_the_contracts():
    assert check(ROOT / "problems", ROOT / "oracle" / "entries.jsonl") == 0


def test_a_missing_asv_commit_is_one_site_error_after_one_board_build(monkeypatch, capsys):
    from optbench import board, site_check

    message = "asv result abc is not in this checkout, so its template pin cannot be read"
    builds: list[Path] = []

    def missing(root: Path) -> dict:
        builds.append(root)
        raise board.MissingAsvCommit(message)

    monkeypatch.setattr(board, "build_board", missing)
    monkeypatch.setattr(site_check, "build_board", missing)
    assert check(ROOT / "problems", ROOT / "oracle" / "entries.jsonl") == 1
    assert capsys.readouterr().out.splitlines()[-2:] == ["site 1", message]
    assert len(builds) == 1


def test_main_oracle_has_every_archived_score():
    rows = [
        json.loads(line)
        for line in (ROOT / "oracle" / "entries.jsonl").read_text(encoding="utf-8").splitlines()
    ]
    assert len(rows) == 151
    assert all(row["commit"] == "0f26b796" for row in rows)


def test_stated_inputs_are_in_the_geometry_store():
    manifest = {
        json.loads(line)["path"]
        for line in (ROOT / "inputs" / "manifest.jsonl").read_text(encoding="utf-8").splitlines()
    }
    assert "website/minimization/lj38/lj38-clusters.tgz" in manifest
    assert "website/saddle-search/pt-island/pt-island.con" in manifest
    assert "website/saddle-search/pt-island/POSCAR_pt_island" in manifest
