import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

from optbench.board import ranked_cells
from optbench.check import load_oracle
from optbench.problems import load_problem
from optbench.site import campaign_problem, problem_html, render
from optbench.site_check import check_site

ROOT = Path(__file__).resolve().parents[1]


def test_small_molecule_atom_counts_span_the_stored_set():
    from optbench.problems import load_all
    from optbench.site_pages import atom_text

    problems = load_all(ROOT / "problems")
    assert atom_text(problems["tsopt/small-molecules-singlets"], ROOT) == "8-24"
    assert atom_text(problems["tsopt/small-molecules-doublets"], ROOT) == "7-25"


def test_a_verification_link_is_rendered_only_when_set():
    from optbench.site_pages import success_note

    linked = {
        "id": "example/toy",
        "metrics": {"required": ["force_calls"]},
        "scoring": {
            "v2": {
                "success": "the search converges.",
                "verification": {
                    "label": "the worked example",
                    "url": "https://example.invalid/check",
                },
            }
        },
    }
    html = success_note(linked)
    assert 'href="https://example.invalid/check"' in html
    assert "the worked example" in html
    bare = {
        "id": "example/toy",
        "metrics": {"required": ["force_calls"]},
        "scoring": {"v2": {"success": "the search converges."}},
    }
    plain = success_note(bare)
    assert "href=" not in plain
    assert "the worked example" not in plain


def test_a_verification_link_renders_without_a_success_rule():
    from optbench.site_pages import success_note

    cost_only = {
        "id": "example/toy",
        "metrics": {"required": ["force_calls"]},
        "scoring": {
            "v2": {
                "cost": "the published mean",
                "verification": {
                    "label": "the worked example",
                    "url": "https://example.invalid/cost",
                },
            }
        },
    }
    html = success_note(cost_only)
    assert "Success on this problem:" not in html
    assert 'href="https://example.invalid/cost"' in html
    assert "the worked example" in html
    empty = {
        "id": "example/toy",
        "metrics": {"required": ["force_calls"]},
        "scoring": {"v2": {"verification": {"label": "the worked example", "url": "https://example.invalid/bare"}}},
    }
    bare_html = success_note(empty)
    assert "Success on this problem:" not in bare_html
    assert 'href="https://example.invalid/bare"' in bare_html


def _git(*args: str) -> bytes:
    return subprocess.run(["git", "-C", str(ROOT), *args], capture_output=True, check=True).stdout


def _checkout_state() -> tuple[bytes, str]:
    status = _git("status", "--porcelain=v1", "-z", "--untracked-files=all")
    return status, hashlib.sha256(_git("diff", "--binary", "HEAD")).hexdigest()


@pytest.fixture(autouse=True)
def _checkout_untouched():
    """No test here writes into the checkout, so a clean tree stays clean."""
    if not (ROOT / ".git").exists():
        yield
        return
    before = _checkout_state()
    yield
    assert _checkout_state() == before


@pytest.fixture(scope="module")
def site(tmp_path_factory) -> Path:
    """The working tree's files, rendered, with this checkout's git objects.

    The board reads the template pin of each asv result at its commit, so
    the copy shares the object store through ``objects/info/alternates``.
    """
    if not (ROOT / ".git").exists():
        pytest.skip("the site tests copy a git checkout")
    root = tmp_path_factory.mktemp("site")
    for raw in _git("ls-files", "-z", "--cached", "--others", "--exclude-standard").split(b"\0"):
        source = ROOT / os.fsdecode(raw)
        if raw and source.is_file():
            target = root / os.fsdecode(raw)
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    for source in (ROOT / "results").rglob("*"):
        if source.is_file():
            target = root / source.relative_to(ROOT)
            if not target.exists():
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(source, target)
    subprocess.run(["git", "init", "-q", str(root)], check=True)
    objects = (ROOT / os.fsdecode(_git("rev-parse", "--git-common-dir").strip())).resolve() / "objects"
    (root / ".git" / "objects" / "info" / "alternates").write_text(f"{objects}\n", encoding="utf-8")
    (root / "docs" / "include").mkdir(parents=True, exist_ok=True)
    (root / "docs" / "include" / "retired-pass.org").write_text("old include\n", encoding="utf-8")
    render(root)
    return root


def test_nav_pages_have_titles_and_the_suites_fold_under_archive():
    org = ROOT / "docs" / "orgmode"
    for name in ("index.org", "run.org", "archive.org", "codes.org", "board.org"):
        text = (org / name).read_text(encoding="utf-8")
        assert "title:nil" not in text
        assert text.startswith("#+TITLE:")
    index = (org / "index.org").read_text(encoding="utf-8")
    assert ":hidden:" in index
    assert "\n   board\n" in index
    assert "generated/suites/minimization" in index
    assert "generated/suites/neb" in index
    assert "generated/suites/accelerated-md" in index
    archive = (org / "archive.org").read_text(encoding="utf-8")
    assert "generated/suites/minimization" not in archive
    assert ".. toctree::" not in archive
    assert ":caption: Archive" in index
    assert index.count("generated/suites/minimization") == 1
    conf = (ROOT / "docs" / "source" / "conf.py").read_text(encoding="utf-8")
    assert '"globaltoc_expand_depth": 0' in conf


def test_suite_pages_name_problems_and_fold_code_spellings(site: Path):
    mlopt = (site / "docs" / "orgmode" / "generated" / "suites" / "mlopt.org").read_text(encoding="utf-8")
    assert "Each problem is its own page." not in mlopt
    assert "data-bench=\"problems\"" in mlopt
    assert "data-bench=\"codes\"" in mlopt
    assert "EMT Pt 38 nanoparticle" in mlopt
    assert "suite-mlopt.svg" in mlopt
    globalopt = (site / "docs" / "orgmode" / "generated" / "suites" / "globalopt.org").read_text(encoding="utf-8")
    assert "Lennard-Jones 150" in globalopt
    assert "TIP4P, N=10" in globalopt
    assert ">lj150<" not in globalopt
    assert ">tip4p10<" not in globalopt
    assert ">pt-island<" not in (site / "docs" / "orgmode" / "generated" / "suites" / "double-ended-saddle-search.org").read_text(encoding="utf-8")
    codes = (site / "docs" / "include" / "codes.org").read_text(encoding="utf-8")
    assert 'href="generated/codes/eon-r2006.html"' not in codes
    assert 'href="generated/codes/eon--develop-f6817b53.html"' not in codes
    assert 'href="generated/codes/eon--svn-r2549.html"' not in codes
    assert 'href="generated/codes/eon--develop-500350d9.html"' not in codes
    assert 'href="generated/codes/not-recorded.html"' in codes
    assert 'href="generated/codes/unknown.html"' not in codes
    assert not (site / "docs" / "orgmode" / "generated" / "codes" / "eon-r2006.org").exists()
    eon_svn = (site / "docs" / "orgmode" / "generated" / "codes" / "eon-svn.org").read_text(encoding="utf-8")
    assert "Eon r2006" in eon_svn
    assert "EON (SVN r2549)" in eon_svn
    recorded = (site / "docs" / "orgmode" / "generated" / "codes" / "not-recorded.org").read_text(encoding="utf-8")
    assert "Newtons Method" in recorded
    assert "ase-BFGS" not in recorded
    assert not (site / "docs" / "orgmode" / "generated" / "codes" / "unknown.org").exists()
    problem = (site / "docs" / "orgmode" / "generated" / "suites" / "mlopt" / "emt-pt38.org").read_text(encoding="utf-8")
    assert "The main metric is" in problem
    assert "bench-sortable" in problem


def test_campaign_names_map_to_problems():
    assert campaign_problem("eon-client-morse-lbfgs") == "minimization/morse-bulk"
    assert campaign_problem("eon-3.5.0-neb-pt-lbfgs") == "neb/Pt-heptamer"
    assert campaign_problem("sella-2.6.0-ts-lj38") == "tsopt/LJ38"
    assert campaign_problem("eon-3.5.0-de-lj38-ci-neb") == "double-ended-saddle-search/lj38"
    assert campaign_problem("eon-3.5.0-saddle-pt-dimer") == "saddle-search/pt-island"
    assert campaign_problem("eon-3.5.0-saddle-pt-classic") == "saddle-search/pt-island"
    assert campaign_problem("rgsaddle-0.2.2-dimer-lbfgs-ts-lj38") == "tsopt/LJ38"
    assert campaign_problem("rgsaddle-0.2.2-dimer-lbfgs-ts-pt") == "tsopt/pt-island"
    assert campaign_problem("rgsaddle-0.2.2-mode-dimer-loweig") == "lowest-eigenvector/lj38"
    assert campaign_problem("rgsaddle-0.2.2-dimer-lbfgs-saddle-pt") == "saddle-search/pt-island"


def test_lj38_table_ranks_the_archived_scores():
    problem = load_problem(ROOT / "problems" / "minimization" / "lj38.toml")
    oracle = load_oracle(ROOT / "oracle" / "entries.jsonl")
    html = problem_html(problem, oracle)
    assert "eon-cg" in html
    assert ">453<" in html
    assert "held out of the original table" in html
    assert "0.01" in html
    assert "bench-plot-data" in html
    assert '"scale": "log"' in html


def _headline_cell(text: str, problem_id: str, field: str, value: str) -> str:
    marker = f'data-board-table="headline" data-problem="{problem_id}"'
    start = text.index(marker)
    cell = f'data-field="{field}">{value}<'
    return text[start : text.index(cell, start) + len(cell)]


def test_rendered_pages_use_the_board_rank(site: Path):
    document = json.loads((site / "results" / "board" / "index.json").read_text(encoding="utf-8"))
    lj38 = document["problems"]["minimization/lj38"]["ranked"][0]
    cells = dict(ranked_cells(lj38, False))
    sota = (site / "docs" / "include" / "sota.org").read_text(encoding="utf-8")
    assert 'data-board-table="headline" data-problem="minimization/lj38"' in sota
    assert 'data-field="current"' not in sota
    assert cells["label"] in sota
    assert f'data-field="par2_mean">{cells["par2_mean"]}<' in sota
    assert "Present sources. The cell is the record." not in sota
    assert "rgmin-lbfgs-0.3.0" not in sota
    assert "eon-3.5.0-lbfgs-m100" not in sota
    collection = (site / "docs" / "include" / "collection.org").read_text(encoding="utf-8")
    assert "Morse bulk" in collection
    assert "No present run is recorded." not in collection
    minimization = (site / "docs" / "orgmode" / "generated" / "suites" / "minimization" / "lj38.org").read_text(
        encoding="utf-8"
    )
    assert 'data-board-table="ranked" data-problem="minimization/lj38"' in minimization
    assert 'data-board-table="family"' in minimization
    assert f'data-field="label">{cells["label"]}<' in minimization
    assert f'data-field="par2_mean">{cells["par2_mean"]}<' in minimization
    assert 'data-field="current"' not in minimization
    assert "<th>Current</th>" not in minimization
    assert 'data-field="rate_low"' not in minimization
    assert 'data-field="rate_high"' not in minimization
    assert "<th>Hessians</th>" in minimization
    assert "<th>FD calls</th>" in minimization
    assert "minimization-lj38-profile.svg" in minimization
    assert "minimization-lj38-profile.webp" in minimization
    assert 'loading="lazy"' in minimization
    assert 'data-board-table="summary"' not in minimization
    assert "<details" not in minimization
    assert "eOn (r2025) · Conjugate Gradients" in minimization
    assert "Present runs. Fewer force calls first." not in minimization
    neb_page = (site / "docs" / "orgmode" / "generated" / "suites" / "neb" / "Pt-heptamer.org").read_text(
        encoding="utf-8"
    )
    assert "not yet on the harness counter" in neb_page
    tsopt = (site / "docs" / "orgmode" / "generated" / "suites" / "tsopt" / "LJ38.org").read_text(encoding="utf-8")
    assert "Sella (0.1.1)" in tsopt
    assert "tsopt-LJ38-profile.svg" in tsopt
    saddle = (site / "docs" / "orgmode" / "generated" / "suites" / "saddle-search" / "pt-island.org").read_text(
        encoding="utf-8"
    )
    assert 'data-board-table="ranked" data-problem="saddle-search/pt-island"' in saddle
    assert 'data-field="label">rgsaddle (0.2.2) · Dimer rotation-skip L-BFGS<' in saddle
    saddle_templates = [
        str(row.get("template") or "")
        for row in document["problems"]["saddle-search/pt-island"]["ranked"]
    ]
    assert any(saddle_templates)
    assert all(
        str(row.get("tuning") or "") != "default"
        for row in document["problems"]["saddle-search/pt-island"]["ranked"]
        if str(row.get("template") or "").endswith("-tuned")
    )
    assert "No full harness row." not in saddle
    entries = [row.get("entry") for row in document.get("client_counter", [])]
    entries.extend(
        row.get("entry") for problem in document["problems"].values() for row in problem.get("ranked", [])
    )
    entries.extend(row.get("entry") for row in document.get("short", []))
    entries.extend(row.get("entry") for row in document.get("withheld", []))
    assert "eon-3.5.0-saddle-pt-dimer" in entries
    assert "not yet on the harness counter" in saddle
    htst_ranked = document["problems"]["hTST/Pt"]["ranked"]
    by_template = {row["template"]: row for row in htst_ranked}
    assert "eon-client/htst-pt-dimer-lbfgs" in by_template
    assert "eon-client/htst-pt-lanczos-lbfgs" in by_template
    assert "tsase/htst-pt-quench-stock" in by_template
    quench = by_template["tsase/htst-pt-quench-stock"]
    assert quench["code"] == "tsase"
    assert quench["n"] == 1
    assert quench["nfailed"] == 0
    assert quench["full_n"] == 1
    assert quench["par2_mean"] == 1712105
    assert quench["median"] == 1712105
    assert quench["cap"] == 20000000
    assert quench["short"] is False
    htst_page = (ROOT / "docs" / "orgmode" / "generated" / "suites" / "hTST" / "Pt.org").read_text(encoding="utf-8")
    assert "Dimer L-BFGS" in htst_page
    assert "Lanczos L-BFGS" in htst_page
    assert "TSASE (1.0 (98aac60)) · quenchDimer+neb-QM" in htst_page
    assert 'data-field="par2_mean">1.7121e+06<' in htst_page
    ranked_html = htst_page.split('data-board-table="ranked" data-problem="hTST/Pt"', 1)[1].split("</table>", 1)[0]
    assert "quenchDimer+neb-QM" in ranked_html
    assert "Dimer L-BFGS" in ranked_html
    assert "Lanczos L-BFGS" in ranked_html
    assert "Per-search cost" not in saddle
    board = (site / "docs" / "include" / "v2-board.org").read_text(encoding="utf-8")
    assert 'data-board-table="headline" data-problem="minimization/lj38"' in board
    assert 'data-board-table="summary"' not in board
    assert "min-width: 40rem" not in (site / "docs" / "source" / "_static" / "optbench.css").read_text(encoding="utf-8")
    codes = (site / "docs" / "include" / "codes.org").read_text(encoding="utf-8")
    assert "Rohit Goswami" in codes
    eon = (site / "docs" / "orgmode" / "generated" / "codes" / "eon.org").read_text(encoding="utf-8")
    assert "4d8b34baf1ba" in eon
    assert "1d71c9445018" in eon
    assert 'data-board-table="code-rows"' in eon
    rgmin = (site / "docs" / "orgmode" / "generated" / "codes" / "rgmin.org").read_text(encoding="utf-8")
    assert "f15726f1c798" in rgmin
    rgsaddle = (site / "docs" / "orgmode" / "generated" / "codes" / "rgsaddle.org").read_text(encoding="utf-8")
    assert "2db34b42e6e0" in rgsaddle
    assert "8fa0eb1559c9" in rgsaddle
    assert not (site / "docs" / "include" / "featured.org").exists()
    assert not list((site / "docs" / "include").glob("*-pass.org"))
    for problem in document["problems"].values():
        if problem.get("ranked") and not problem.get("profile"):
            suite, _, name = problem["id"].partition("/")
            page = (site / "docs" / "orgmode" / "generated" / "suites" / suite / f"{name}.org").read_text(
                encoding="utf-8"
            )
            assert problem["profile_gap"]
            assert problem["profile_gap"] in page
    assert check_site(site) == []


def test_a_stale_summary_number_fails_the_check(site: Path):
    document = json.loads((site / "results" / "board" / "index.json").read_text(encoding="utf-8"))
    top = document["problems"]["minimization/lj38"]["ranked"][0]
    par2 = dict(ranked_cells(top, False))["par2_mean"]
    path = site / "docs" / "include" / "v2-board.org"
    original = path.read_text(encoding="utf-8")
    needle = f'data-field="par2_mean">{par2}<'
    assert _headline_cell(original, "minimization/lj38", "par2_mean", par2)
    start = original.index('data-board-table="headline" data-problem="minimization/lj38"')
    pos = original.index(needle, start)
    path.write_text(original[:pos] + 'data-field="par2_mean">1<' + original[pos + len(needle) :], encoding="utf-8")
    try:
        errors = check_site(site)
        assert errors
        assert any("par2" in line and "minimization/lj38" in line for line in errors)
    finally:
        path.write_text(original, encoding="utf-8")


def test_an_lbfgs_comment_does_not_fill_a_fire_row():
    from optbench.board import _archive_tuning
    from optbench.dat import normalize

    rows = {
        row["entry"]: row
        for row in load_oracle(ROOT / "oracle" / "entries.jsonl")
        if f"{row['suite']}/{row['problem']}" == "minimization/morse-bulk"
    }

    def tuning(entry: str) -> str:
        row = rows[entry]
        fields, _renamed = normalize(row["fields"])
        method = str(fields.get("algorithm") or fields.get("preset") or fields.get("method") or row.get("entry") or "")
        return _archive_tuning(ROOT, row, method)

    assert tuning("eon-fire") == ""
    assert tuning("eon-lbfgs") == (
        "memory 100, max move 0.2, initial diagonal inverse hessian 0.04 distance squared per energy"
    )
    assert tuning("optim") == "memory 100, max move 2.0"


def test_a_stale_ranked_number_fails_the_check(site: Path):
    document = json.loads((site / "results" / "board" / "index.json").read_text(encoding="utf-8"))
    top = document["problems"]["minimization/lj38"]["ranked"][0]
    par2 = dict(ranked_cells(top, False))["par2_mean"]
    path = site / "docs" / "orgmode" / "generated" / "suites" / "minimization" / "lj38.org"
    original = path.read_text(encoding="utf-8")
    needle = f'data-field="par2_mean">{par2}<'
    assert needle in original
    path.write_text(original.replace(needle, 'data-field="par2_mean">1<', 1), encoding="utf-8")
    try:
        errors = check_site(site)
        assert errors
        assert any("par2_mean" in line and "minimization/lj38" in line for line in errors)
    finally:
        path.write_text(original, encoding="utf-8")


def test_leaderboard_shows_stored_calls_and_a_blank_median():
    """Best and Median show stored call counts that differ from the PAR-2."""
    from optbench.site_pages import code_summaries, leaderboard_html

    problem = {"id": "neb/Pt-heptamer"}
    stored = {
        "code": "GPRidge",
        "label": "GPRidge",
        "unit": "force calls",
        "tuning": "adjusted",
        "min_calls": 19,
        "median_calls": 26,
        "par2_mean": 29.0769,
        "rank_cost": 29.0769,
        "nfailed": 0,
        "n": 13,
        "success_rate": 1.0,
    }
    missing_median = {
        "code": "Eon svn",
        "label": "Eon svn",
        "unit": "force calls",
        "min_calls": 4579,
        "par2_mean": 508011,
        "rank_cost": 508011,
        "nfailed": 0,
        "n": 100,
        "success_rate": 1.0,
    }
    items = code_summaries(problem, [stored, missing_median], [])
    html = leaderboard_html(items, show_problem=False, bench="calls")
    body = html.split("<tbody>", 1)[1].split("</tbody>", 1)[0]
    rows = [part for part in body.split("<tr") if 'data-label="Best"' in part]
    assert len(rows) == 2

    def cell(row: str, label: str) -> str:
        chunk = row.split(f'data-label="{label}">', 1)[1]
        if label == "Best":
            return chunk.split('class="bar-num">', 1)[1].split("<", 1)[0]
        return chunk.split("<", 1)[0]

    assert "GPRidge" in rows[0]
    assert cell(rows[0], "Best") == "19"
    assert cell(rows[0], "Median") == "26"
    assert cell(rows[0], "PAR-2") == "29.0769"
    assert "Eon svn" in rows[1]
    assert cell(rows[1], "Median") == "—"


def test_code_page_check_uses_the_tuning_cell():
    from optbench.board import ranked_cells
    from optbench.families import tuning_text
    from optbench.site_check import _cell_map, _check_code_rows, _parse_tables

    label = "GMIN (aac1548a8aec) · basin hopping"
    cheaper = {
        "label": label,
        "tuning": "",
        "origin": "archive",
        "family": "global",
        "family_rank": 6,
        "unit": "force calls",
        "par2_mean": 33521,
        "cap": 1000000,
        "published": 33521,
        "median_calls": 27461.5,
        "mean_calls": 33521,
        "hessian_calls": 0,
        "fd_calls": 0,
        "nfailed": 0,
        "n": 12,
    }
    panel = dict(cheaper)
    panel.update(
        tuning="gmin panel",
        family_rank=7,
        par2_mean=40697,
        published=40697,
        median_calls=37047.5,
        mean_calls=40697,
    )
    document = {"problems": {"globalopt/morse-m55r6": {"ranked": [cheaper, panel]}}}

    def page_row(board_row: dict) -> dict:
        cells = [
            {"attrs": {"data-field": field}, "text": value}
            for field, value in ranked_cells(board_row, False)
        ]
        return {
            "attrs": {"data-problem": "globalopt/morse-m55r6", "data-label": label},
            "cells": cells,
        }

    assert _check_code_rows("page", {"rows": [page_row(panel), page_row(cheaper)]}, document) == []

    text = (ROOT / "docs/orgmode/generated/codes/gmin.org").read_text(encoding="utf-8")
    tables = [
        item for item in _parse_tables(text) if item["attrs"].get("data-board-table") == "code-rows"
    ]
    found: dict[str, list[tuple[str, str]]] = {}
    for table in tables:
        for row in table["rows"]:
            problem = row["attrs"].get("data-problem", "")
            cells = _cell_map(row)
            wanted = problem in {"globalopt/morse-m55r6", "globalopt/morse-m80r6"}
            if wanted and cells.get("label") == label:
                found.setdefault(problem, []).append(
                    (cells.get("tuning", ""), cells.get("published", ""))
                )
    blank = tuning_text({})
    assert sorted(found["globalopt/morse-m55r6"]) == [("gmin panel", "40697"), (blank, "33521")]
    assert sorted(found["globalopt/morse-m80r6"]) == [("gmin panel", "402871"), (blank, "405411")]
