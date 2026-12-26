"""Behaviour of the v2 board built from committed result files."""

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from optbench.board import (
    MissingAsvCommit,
    build_board,
    headline_table,
    render_board_plots,
    render_problem_section,
    write_board,
)
from optbench.score import rate_interval

PIN = "a" * 40
OTHER = "b" * 40


def _problem(root: Path, starts: int = 2, cap: int = 10) -> None:
    path = root / "problems" / "minimization" / "toy.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\n".join(
            [
                'id = "minimization/toy"',
                'title = "Toy"',
                'suite = "minimization"',
                'problem = "toy"',
                'contract = "stated"',
                "",
                "[sample]",
                f"starts = {starts}",
                "",
                "[convergence]",
                "force_norm = 0.01",
                f"max_force_calls = {cap}",
                "",
                "[metrics]",
                'required = ["force_calls"]',
                "",
            ]
        ),
        encoding="utf-8",
    )


def _template(root: Path, template_id: str = "toy/fast", *, images: int | None = None) -> None:
    path = root / "templates" / f"{template_id}.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [
        f'id = "{template_id}"',
        'engine = "toy"',
        'problem = "minimization/toy"',
        'code = "toy"',
        'code_version = "1.0"',
        f'commit = "{PIN}"',
        'tuning = "default"',
    ]
    if images is not None:
        lines.append('reducer = "per_image"')
        lines.append("")
        lines.append("[neb]")
        lines.append(f"moving_images = {images}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _registry(root: Path, commit: str = PIN) -> None:
    path = root / "codes" / "registry.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\n".join(
            [
                "[[code]]",
                'id = "toy"',
                'name = "toy"',
                f'commit = "{commit}"',
                "",
            ]
        ),
        encoding="utf-8",
    )


def _dat(
    root: Path,
    stem: str,
    commit: str,
    *,
    counter: str = "harness",
    template: str = "toy/fast",
    version: str = "1.0",
    code: str = "toy",
    problem: str = "minimization/toy",
) -> Path:
    path = root / "results" / "campaign" / f"{stem}.dat"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\n".join(
            [
                "force_calls 1",
                "nfailed 0",
                f"code {code}",
                f"code_version {version}",
                f"commit {commit}",
                f"template {template}",
                f"problem {problem}",
                f"counter {counter}",
                "tuning default",
                "",
            ]
        ),
        encoding="utf-8",
    )
    return path


def _starts(root: Path, stem: str, rows: list[dict]) -> None:
    path = root / "results" / "campaign" / f"{stem}.starts.jsonl"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(json.dumps(row) + "\n" for row in rows), encoding="utf-8")


def _row(calls: float, success: bool, start: str, failure: str | None = None) -> dict:
    record = {"force_calls": calls, "success": success, "start": start, "counter": "harness"}
    if not success:
        record["failure"] = failure or "cap"
    return record


def test_full_harness_row_is_ranked_by_par2(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN)
    _starts(
        tmp_path,
        "toy-fast",
        [_row(3, True, "0"), _row(10, False, "1", "cap")],
    )

    document = build_board(tmp_path)
    problem = document["problems"]["minimization/toy"]
    assert problem["short"] == []
    assert problem["not_comparable"] == []
    assert len(problem["ranked"]) == 1
    row = problem["ranked"][0]
    assert row["template"] == "toy/fast"
    assert row["par2_mean"] == (3 + 20) / 2
    assert row["mean_calls"] == (3 + 10) / 2
    assert row["median_calls"] == (3 + 10) / 2
    assert row["min_calls"] == 3
    assert row["max_calls"] == 10
    assert row["n"] == 2
    assert row["nfailed"] == 1
    assert row["failures"]["cap"] == 1
    assert row["success_rate"] == 0.5
    low, high = rate_interval(1, 2)
    assert low < row["success_rate"] < high or low == high
    assert row["registry_match"] is True
    assert row["short"] is False
    assert "rate_low" not in row or row.get("rate_low") is None


def test_a_full_row_shows_a_repeated_energy_without_leaving_the_table(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    path = _dat(tmp_path, "toy-fast", PIN)
    path.write_text(
        path.read_text(encoding="utf-8")
        + "finding 1 of 2 starts at -1.00000000; lowest energy -2.00000000\n",
        encoding="utf-8",
    )
    _starts(tmp_path, "toy-fast", [_row(3, True, "0"), _row(4, True, "1")])

    document = build_board(tmp_path)
    problem = document["problems"]["minimization/toy"]
    assert problem["short"] == []
    assert problem["ranked"][0]["finding"] == "1 of 2 starts at -1.00000000; lowest energy -2.00000000"
    html = render_problem_section(problem, set())
    assert "<h3>Findings</h3>" in html
    assert "1 of 2 starts at -1.00000000; lowest energy -2.00000000" in html
    assert "1 of 2 starts at -1.00000000; lowest energy -2.00000000" in headline_table(problem)


def test_short_grid_stays_off_the_ranked_table(tmp_path: Path):
    _problem(tmp_path, starts=4, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN)
    _starts(tmp_path, "toy-fast", [_row(3, True, "0"), _row(4, True, "1")])

    document = build_board(tmp_path)
    problem = document["problems"]["minimization/toy"]
    assert problem["ranked"] == []
    assert len(problem["short"]) == 1
    short = problem["short"][0]
    assert short["n"] == 2
    assert short["short_reason"] == "scored 2 of 4 starts"
    assert document["short"][0]["template"] == "toy/fast"


def test_a_template_sample_is_its_own_full_set(tmp_path: Path):
    _problem(tmp_path, starts=13, cap=20000000)
    _template(tmp_path)
    path = tmp_path / "templates" / "toy" / "fast.toml"
    path.write_text(path.read_text(encoding="utf-8") + "\n[sample]\nstarts = 1\n", encoding="utf-8")
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN)
    _starts(tmp_path, "toy-fast", [_row(1712105, True, "pt")])

    document = build_board(tmp_path)
    problem = document["problems"]["minimization/toy"]
    assert problem["full_n"] == 13
    assert problem["short"] == []
    row = problem["ranked"][0]
    assert row["n"] == 1
    assert row["nfailed"] == 0
    assert row["full_n"] == 1
    assert row["par2_mean"] == 1712105
    assert row["median"] == 1712105
    assert row["cap"] == 20000000
    assert row["short"] is False


def test_duplicate_files_are_kept_and_the_registry_commit_is_current(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    _template(tmp_path)
    _registry(tmp_path, PIN)
    kept = _dat(tmp_path, "toy-fast-old", OTHER)
    current = _dat(tmp_path, "toy-fast", PIN)
    _starts(tmp_path, "toy-fast-old", [_row(4, True, "0"), _row(4, True, "1")])
    _starts(tmp_path, "toy-fast", [_row(3, True, "0"), _row(3, True, "1")])

    document = build_board(tmp_path)
    ranked = document["problems"]["minimization/toy"]["ranked"]
    assert len(ranked) == 1
    assert ranked[0]["commit"] == PIN
    assert ranked[0]["par2_mean"] == 3
    assert kept.is_file()
    assert current.is_file()

    tied = tmp_path / "results" / "campaign" / "toy-fast-tied.dat"
    tied.write_text(current.read_text(encoding="utf-8").replace(PIN, OTHER), encoding="utf-8")
    _starts(tmp_path, "toy-fast-tied", [_row(3, True, "0"), _row(3, True, "1")])
    tied_board = build_board(tmp_path)["problems"]["minimization/toy"]["ranked"]
    assert [row["commit"] for row in tied_board] == [PIN]


def test_client_counter_is_not_on_the_ranked_board(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN, counter="client")
    _starts(tmp_path, "toy-fast", [_row(3, True, "0"), _row(4, True, "1")])

    document = build_board(tmp_path)
    problem = document["problems"]["minimization/toy"]
    assert problem["ranked"] == []
    assert len(problem["not_comparable"]) == 1
    assert problem["not_comparable"][0]["counter"] == "client"
    assert document["short"] == []


def test_a_dat_with_no_value_is_listed_and_left_in_place(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    path = tmp_path / "results" / "campaign" / "broken.dat"
    path.parent.mkdir(parents=True)
    path.write_text("force_calls\n", encoding="utf-8")

    document = build_board(tmp_path)
    assert document["ranked_count"] == 0
    assert len(document["unparsed"]) == 1
    assert document["unparsed"][0]["path"] == "results/campaign/broken.dat"
    assert "no value" in document["unparsed"][0]["note"]
    assert path.read_text(encoding="utf-8") == "force_calls\n"


def test_a_problem_without_a_sample_count_does_not_invent_one(tmp_path: Path):
    path = tmp_path / "problems" / "saddle-search" / "island.toml"
    path.parent.mkdir(parents=True)
    path.write_text(
        "\n".join(
            [
                'id = "saddle-search/island"',
                'title = "Island"',
                'suite = "saddle-search"',
                'problem = "island"',
                'contract = "stated"',
                "",
                "[metrics]",
                'required = ["force_calls"]',
                "",
            ]
        ),
        encoding="utf-8",
    )
    template = tmp_path / "templates" / "toy" / "fast.toml"
    template.parent.mkdir(parents=True)
    template.write_text(
        "\n".join(
            [
                'id = "toy/fast"',
                'engine = "toy"',
                'problem = "saddle-search/island"',
                'code = "toy"',
                'code_version = "1.0"',
                f'commit = "{PIN}"',
                "",
            ]
        ),
        encoding="utf-8",
    )
    _registry(tmp_path)
    short = _dat(tmp_path, "short", PIN)
    short.write_text(
        short.read_text(encoding="utf-8").replace("problem minimization/toy", "problem saddle-search/island"),
        encoding="utf-8",
    )
    wide = _dat(tmp_path, "wide", PIN)
    wide.write_text(
        wide.read_text(encoding="utf-8").replace("problem minimization/toy", "problem saddle-search/island"),
        encoding="utf-8",
    )
    _starts(tmp_path, "short", [_row(3, True, "0"), _row(4, True, "1")])
    _starts(tmp_path, "wide", [_row(3, True, str(index)) for index in range(4)])

    problem = build_board(tmp_path)["problems"]["saddle-search/island"]
    assert problem["full_n"] is None
    assert problem["short"] == []
    assert [row["n"] for row in problem["ranked"]] == [4]


def test_ranked_false_stays_off_the_table(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    path = _dat(tmp_path, "toy-fast", PIN)
    path.write_text(path.read_text(encoding="utf-8") + "ranked false\n", encoding="utf-8")
    _starts(tmp_path, "toy-fast", [_row(3, True, "0"), _row(4, True, "1")])

    problem = build_board(tmp_path)["problems"]["minimization/toy"]
    assert problem["ranked"] == []
    assert problem["short"][0]["short_reason"] == "result file sets ranked false"
    path.write_text(path.read_text(encoding="utf-8") + "potential ljcluster (shifted, cutoff 15)\n", encoding="utf-8")
    problem = build_board(tmp_path)["problems"]["minimization/toy"]
    assert problem["ranked"] == []
    assert problem["short"][0]["short_reason"] == (
        "result file sets ranked false; potential ljcluster (shifted, cutoff 15)"
    )


def test_per_image_band_uses_the_image_cost(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=100)
    _template(tmp_path, images=2)
    _registry(tmp_path)
    dat = _dat(tmp_path, "toy-fast", PIN)
    dat.write_text(dat.read_text(encoding="utf-8") + "reducer per_image\n", encoding="utf-8")
    _starts(
        tmp_path,
        "toy-fast",
        [
            {"force_calls": 10, "success": True, "start": "0", "counter": "harness"},
            {"force_calls": 20, "success": True, "start": "1", "counter": "harness"},
        ],
    )

    row = build_board(tmp_path)["problems"]["minimization/toy"]["ranked"][0]
    assert row["call_unit"] == "total"
    assert row["par2_mean"] == (10 + 20) / 2
    assert row["mean_calls"] == (10 + 20) / 2
    assert row["mean_per_image"] == (5 + 10) / 2


def _asv_track(
    root: Path,
    prefix: str,
    calls: list[float],
    *,
    commit: str = "c" * 40,
    failures: list[str | None] | None = None,
    wrong: list[bool] | None = None,
) -> None:
    machine = root / "results" / "asv" / "testbox"
    machine.mkdir(parents=True, exist_ok=True)
    (machine / "machine.json").write_text(
        json.dumps({"machine": "testbox", "version": 1}) + "\n",
        encoding="utf-8",
    )
    params = [["'0'"], [f"'{index}'" for index in range(len(calls))]]
    columns = ["result", "params", "version", "started_at", "duration"]
    if failures is None:
        outcomes: list[str | None] = [None] * len(calls)
        for index, flag in enumerate(wrong or []):
            if flag:
                outcomes[index] = "wrong_stationary"
    else:
        outcomes = list(failures)
    tracks = {
        "track_force_calls": list(calls),
        "track_success": [1.0 if failure is None else 0.0 for failure in outcomes],
    }
    for name in ("cap", "wrong_stationary", "divergence", "crash"):
        tracks[f"track_failure_{name}"] = [1.0 if failure == name else 0.0 for failure in outcomes]
    results = {f"{prefix}.{name}": [value, params, "v", 0, 0.1] for name, value in tracks.items()}
    payload = {
        "commit_hash": commit,
        "env_name": "py",
        "date": 1,
        "params": {"machine": "testbox"},
        "python": "3.12",
        "requirements": {},
        "env_vars": {},
        "result_columns": columns,
        "results": results,
        "durations": {},
        "version": 2,
    }
    (machine / f"{commit[:8]}-py.json").write_text(json.dumps(payload), encoding="utf-8")


def _asv_one_start(root: Path) -> None:
    _asv_track(root, "bench_lj38.Lj38EonLbfgsM20", [4.0])


def test_one_start_asv_grid_is_partial(tmp_path: Path):
    _problem(tmp_path, starts=1000, cap=10000)
    problem = tmp_path / "problems" / "minimization" / "toy.toml"
    text = problem.read_text(encoding="utf-8").replace('id = "minimization/toy"', 'id = "minimization/lj38"')
    text = text.replace('problem = "toy"', 'problem = "lj38"')
    text = text.replace('title = "Toy"', 'title = "Lennard-Jones 38 clusters"')
    problem.write_text(text, encoding="utf-8")
    template = tmp_path / "templates" / "eon-client" / "lbfgs-m20.toml"
    template.parent.mkdir(parents=True)
    template.write_text(
        "\n".join(
            [
                'id = "eon-client/lbfgs-m20"',
                'engine = "eon"',
                'problem = "minimization/lj38"',
                'code = "eOn"',
                'code_version = "3.5.0"',
                f'commit = "{PIN}"',
                "",
            ]
        ),
        encoding="utf-8",
    )
    _asv_one_start(tmp_path)

    document = build_board(tmp_path)
    short_rows = [row for row in document["short"] if row["entry"].endswith("Lj38EonLbfgsM20")]
    assert len(short_rows) == 1
    assert short_rows[0]["n"] == 1
    assert short_rows[0]["short"] is True
    assert short_rows[0]["short_reason"] == "scored 1 of 1000 starts"
    ranked = [
        row
        for problem_rows in document["problems"].values()
        for row in problem_rows["ranked"]
        if str(row["entry"]).endswith("Lj38EonLbfgsM20")
    ]
    assert ranked == []


def test_a_shared_profile_label_names_the_tuning():
    from optbench.board import _aligned_costs

    bare = "rgmin (0.4.1) · NEWTON"
    rows = [
        {
            "label": bare,
            "tuning": "default",
            "path": "results/asv/" + "a" * 40,
            "_profile": [("0", 1.0), ("1", 2.0)],
        },
        {
            "label": bare,
            "tuning": "tuned",
            "path": "results/asv/" + "b" * 40,
            "_profile": [("0", 3.0), ("1", 4.0)],
        },
    ]
    costs, reason = _aligned_costs(rows)
    assert reason == ""
    assert set(costs) == {f"{bare} · default", f"{bare} · tuned"}
    assert costs[f"{bare} · tuned"] == [3.0, 4.0]
    alone, alone_reason = _aligned_costs([rows[0]])
    assert alone_reason == ""
    assert set(alone) == {bare}


def test_profile_lines_up_the_same_starts(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=100)
    _template(tmp_path, "toy/cheap")
    _template(tmp_path, "toy/dear")
    _registry(tmp_path)
    _dat(tmp_path, "cheap", PIN, template="toy/cheap")
    _dat(tmp_path, "dear", PIN, template="toy/dear")
    _starts(tmp_path, "cheap", [_row(2, True, "cluster_0000.con"), _row(2, True, "cluster_0001.con")])
    _starts(tmp_path, "dear", [_row(4, True, "0"), _row(4, True, "1")])

    written = write_board(tmp_path, tmp_path / "board", site=True)
    problem = written["problems"]["minimization/toy"]
    rho = problem["profile"]["rho"]
    cheap = next(label for label in rho if "toy/cheap" in label)
    dear = next(label for label in rho if "toy/dear" in label)
    assert rho[cheap][0] == 1.0
    assert rho[dear][0] == 0.0
    assert rho[cheap][1] == 1.0
    assert rho[dear][1] == 1.0
    profile_svg = (tmp_path / "board" / "plots" / "minimization-toy-profile.svg").read_text(encoding="utf-8")
    assert "DejaVuSans-" not in profile_svg
    assert profile_svg.count("<use") < 40
    assert (tmp_path / "board" / "plots" / "minimization-toy-profile.png").stat().st_size > 0
    assert (tmp_path / "board" / "plots" / "minimization-toy-profile.webp").read_bytes().startswith(b"RIFF")
    assert (tmp_path / "board" / "plots" / "minimization-toy-cost.svg").stat().st_size > 0
    assert (tmp_path / "board" / "plots" / "minimization-toy-cost.png").stat().st_size > 0
    assert (tmp_path / "board" / "plots" / "minimization-toy-cost.webp").read_bytes().startswith(b"RIFF")
    include = (tmp_path / "docs" / "include" / "v2-board.org").read_text(encoding="utf-8")
    assert "toy (1.0)" in include
    assert "PAR-2" in include
    page = json.loads((tmp_path / "board" / "index.json").read_text(encoding="utf-8"))
    assert page["ranked_count"] == 2


def test_svg_coordinates_agree_when_the_last_digit_moves():
    from optbench.board import _stabilize_svg

    left = '<use xlink:href="#m97dde00479" x="66.36" y="248.376426"/>'
    right = '<use xlink:href="#m97dde00479" x="66.36" y="248.376425"/>'
    assert _stabilize_svg(left) == _stabilize_svg(right)
    body = '<rect x="60.6" y="26.16" width="447" height="235.44"/>'
    first = (
        '<g clip-path="url(#p2e9d6e0038)"></g>'
        f'<clipPath id="p2e9d6e0038">{body}</clipPath>'
    )
    second = (
        '<g clip-path="url(#pcdea5c2060)"></g>'
        f'<clipPath id="pcdea5c2060">{body}</clipPath>'
    )
    assert _stabilize_svg(first) == _stabilize_svg(second)
    assert "p2e9d6e0038" not in _stabilize_svg(first)
    linked = f'<use xlink:href="#p2e9d6e0038"/><clipPath id="p2e9d6e0038">{body}</clipPath>'
    assert "p2e9d6e0038" not in _stabilize_svg(linked)
    declared = '<?xml version="1.0" encoding="utf-8" standalone="no"?>\n<svg/>'
    assert _stabilize_svg(declared).startswith('<?xml version="1.0"')


def test_plot_bytes_match_across_two_writes(tmp_path: Path):
    from optbench.board import _write_plots

    profile = {"taus": [1.0, 2.0], "rho": {"a": [0.0, 1.0]}, "solved": 1, "area_log10": 0.0}
    ranked = [{"success_rate": 1.0, "par2_mean": 3.0, "median": 3.0}]
    first = tmp_path / "a"
    second = tmp_path / "b"
    _write_plots("minimization/toy", ranked, profile, first)
    _write_plots("minimization/toy", ranked, profile, second)
    for name in (
        "minimization-toy-profile.svg",
        "minimization-toy-cost.svg",
        "minimization-toy-profile.png",
        "minimization-toy-cost.png",
        "minimization-toy-profile.webp",
        "minimization-toy-cost.webp",
    ):
        assert (first / name).read_bytes() == (second / name).read_bytes()


def test_a_partial_problem_drops_a_plot_left_from_an_earlier_run(tmp_path: Path):
    _problem(tmp_path, starts=4, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN)
    _starts(tmp_path, "toy-fast", [_row(1, True, "0"), _row(1, True, "1")])
    plots = tmp_path / "board" / "plots"
    plots.mkdir(parents=True)
    stale = plots / "minimization-toy-profile.svg"
    stale.write_text("stale", encoding="utf-8")
    site = tmp_path / "docs" / "source" / "_static" / "board"
    site.mkdir(parents=True)
    site_stale = site / "minimization-toy-cost.png"
    site_stale.write_text("stale", encoding="utf-8")
    site_webp = site / "minimization-toy-profile.webp"
    site_webp.write_bytes(b"stale-webp")

    written = write_board(tmp_path, tmp_path / "board", site=True)

    assert written["problems"]["minimization/toy"]["ranked"] == []
    assert not stale.exists()
    assert not site_stale.exists()
    assert not site_webp.exists()
    assert list(plots.iterdir()) == []
    assert list(site.iterdir()) == []


def test_only_the_newest_full_version_is_ranked(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10)
    _template(tmp_path)
    _registry(tmp_path)
    old = _dat(tmp_path, "old", PIN, version="0.4.0")
    current = _dat(tmp_path, "current", PIN, version="0.4.1")
    _dat(tmp_path, "short", PIN, version="0.4.2")
    _starts(tmp_path, "old", [_row(4, True, "0"), _row(4, True, "1")])
    _starts(tmp_path, "current", [_row(3, True, "0"), _row(3, True, "1")])
    _starts(tmp_path, "short", [_row(1, True, "0")])

    problem = build_board(tmp_path)["problems"]["minimization/toy"]
    assert [row["code_version"] for row in problem["ranked"]] == ["0.4.1", "0.4.0"]
    assert [row["code_version"] for row in problem["short"]] == ["0.4.2"]
    assert old.is_file()
    assert current.is_file()


def test_two_codes_on_one_band_rank_the_same_total(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10000)
    problem_path = tmp_path / "problems" / "minimization" / "toy.toml"
    problem_path.write_text(problem_path.read_text(encoding="utf-8") + "\n[band]\ninterior_images = 8\n", encoding="utf-8")
    _template(tmp_path, "toy/ase")
    _template(tmp_path, "toy/eon")
    _registry(tmp_path)
    _dat(tmp_path, "ase-band", PIN, template="toy/ase", code="ASE")
    _dat(tmp_path, "eon-band", PIN, template="toy/eon", code="eOn")
    _starts(
        tmp_path,
        "ase-band",
        [
            {"force_calls": 80, "success": True, "start": "0", "counter": "harness"},
            {"force_calls": 160, "success": True, "start": "1", "counter": "harness"},
        ],
    )
    _starts(
        tmp_path,
        "eon-band",
        [
            {
                "force_calls": 10,
                "raw": 80,
                "count_key": "force_calls_neb",
                "success": True,
                "start": "0",
                "counter": "harness",
            },
            {
                "force_calls": 20,
                "raw": 160,
                "count_key": "force_calls_neb",
                "success": True,
                "start": "1",
                "counter": "harness",
            },
        ],
    )
    _dat(tmp_path, "bare", OTHER, template="toy/ase")
    _starts(
        tmp_path,
        "bare",
        [{"force_calls": 10, "success": True, "start": "0", "counter": "harness", "call_unit": "per_image"}],
    )
    # Drop the image count for that third file by giving it a problem with no band.
    bare = tmp_path / "results" / "campaign" / "bare.dat"
    bare.write_text(
        bare.read_text(encoding="utf-8").replace("problem minimization/toy", "problem minimization/plain"),
        encoding="utf-8",
    )
    plain = tmp_path / "problems" / "minimization" / "plain.toml"
    plain.write_text(
        problem_path.read_text(encoding="utf-8")
        .replace('id = "minimization/toy"', 'id = "minimization/plain"')
        .replace('problem = "toy"', 'problem = "plain"')
        .replace("[band]\ninterior_images = 8\n", ""),
        encoding="utf-8",
    )
    plain_template = tmp_path / "templates" / "toy" / "plain.toml"
    plain_template.write_text(
        (tmp_path / "templates" / "toy" / "ase.toml").read_text(encoding="utf-8").replace("toy/ase", "toy/plain").replace(
            "minimization/toy", "minimization/plain"
        ),
        encoding="utf-8",
    )
    bare.write_text(bare.read_text(encoding="utf-8").replace("template toy/ase", "template toy/plain"), encoding="utf-8")

    document = build_board(tmp_path)
    ranked = document["problems"]["minimization/toy"]["ranked"]
    assert len(ranked) == 2
    units = {row["call_unit"] for row in ranked}
    means = {row["mean_calls"] for row in ranked}
    per = {row["mean_per_image"] for row in ranked}
    assert units == {"total"}
    assert means == {120}
    assert per == {15}
    assert "minimization/plain" not in document["problems"]
    assert any(
        row["problem"] == "minimization/plain" and "image count" in row["note"] for row in document["unparsed"]
    )


def test_a_campaign_and_its_asv_track_are_one_row(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10000)
    problem = tmp_path / "problems" / "minimization" / "toy.toml"
    text = problem.read_text(encoding="utf-8").replace('id = "minimization/toy"', 'id = "minimization/lj38"')
    text = text.replace('problem = "toy"', 'problem = "lj38"')
    problem.write_text(text, encoding="utf-8")
    template = tmp_path / "templates" / "rgmin" / "lj38-lbfgs.toml"
    template.parent.mkdir(parents=True)
    template.write_text(
        "\n".join(
            [
                'id = "rgmin/lj38-lbfgs"',
                'engine = "rgmin"',
                'problem = "minimization/lj38"',
                'code = "rgmin"',
                'code_version = "0.4.1"',
                f'commit = "{PIN}"',
                "",
            ]
        ),
        encoding="utf-8",
    )
    _dat(
        tmp_path,
        "rgmin-lj38",
        PIN,
        template="rgmin/lj38-lbfgs",
        version="0.4.1",
        code="rgmin",
        problem="minimization/lj38",
    )
    _starts(tmp_path, "rgmin-lj38", [_row(10, True, "0"), _row(20, True, "1")])
    _asv_track(tmp_path, "bench_rgmin.RgminLj38Lbfgs", [10.0, 20.0])

    ranked = build_board(tmp_path)["problems"]["minimization/lj38"]["ranked"]
    assert len(ranked) == 1
    assert ranked[0]["source"] == "campaign, asv"
    assert ranked[0]["n"] == 2
    assert ranked[0]["mean_calls"] == 15
    assert ranked[0]["par2_mean"] == 15


def test_a_campaign_record_and_an_asv_track_of_the_same_starts_share_one_par2(tmp_path: Path, monkeypatch):
    from optbench import board

    budget = 250000
    _problem(tmp_path, starts=3, cap=budget)
    _template(tmp_path)
    template = tmp_path / "templates" / "toy" / "fast.toml"
    template.write_text(template.read_text(encoding="utf-8") + "failure_cap = 10000\n", encoding="utf-8")
    _registry(tmp_path)
    monkeypatch.setattr(
        board,
        "_benchmark_index",
        lambda: {"bench_toy.ToyFast": {"template": "toy/fast", "problem": "minimization/toy", "cap": 10000}},
    )
    _dat(tmp_path, "toy-fast", PIN)
    _starts(
        tmp_path,
        "toy-fast",
        [_row(100, True, "0"), _row(10000, False, "1", "cap"), _row(5007, False, "2", "divergence")],
    )
    _asv_track(tmp_path, "bench_toy.ToyFast", [100.0, 10000.0, 5007.0], failures=[None, "cap", "divergence"])

    problems = board.load_all(tmp_path / "problems")
    templates = {item["id"]: item for item in board.list_templates(tmp_path)}
    campaign, _ = board._campaign_rows(tmp_path, problems, templates)
    tracked, _, _ = board._asv_rows(tmp_path, problems, templates)
    expected = (100 + 2 * (2 * budget)) / 3
    assert [row["cap"] for row in campaign + tracked] == [budget, budget]
    assert campaign[0]["par2_mean"] == pytest.approx(expected)
    assert tracked[0]["par2_mean"] == campaign[0]["par2_mean"]

    ranked = build_board(tmp_path)["problems"]["minimization/toy"]["ranked"]
    assert [(row["source"], row["n"], row["nfailed"]) for row in ranked] == [("campaign, asv", 3, 2)]


def test_an_asv_row_carries_the_client_build_its_module_checks(tmp_path: Path, monkeypatch):
    import subprocess

    from optbench import board

    _problem(tmp_path, starts=2, cap=10000)
    _template(tmp_path)
    _registry(tmp_path, PIN)
    registry = tmp_path / "codes" / "registry.toml"
    registry.write_text(
        registry.read_text(encoding="utf-8") + f'[[code]]\nid = "toy-develop"\nname = "toy"\ncommit = "{OTHER}"\n',
        encoding="utf-8",
    )
    module = tmp_path / "benchmarks" / "bench_toy.py"
    module.parent.mkdir()
    module.write_text(f'TOY_COMMIT = "{OTHER}"\nTOY_TOKEN = "{OTHER[:7]}"\n', encoding="utf-8")
    git = ["git", "-C", str(tmp_path), "-c", "user.name=Board Test", "-c", "user.email=board@example.invalid"]
    subprocess.run([*git, "init", "-q"], check=True)
    subprocess.run([*git, "add", "-A"], check=True)
    subprocess.run([*git, "commit", "-q", "-m", "toy pins"], check=True)
    head = subprocess.run([*git, "rev-parse", "HEAD"], check=True, capture_output=True, text=True).stdout.strip()
    monkeypatch.setattr(
        board,
        "_benchmark_index",
        lambda: {
            "bench_toy.ToyFast": {"template": "toy/fast", "problem": "minimization/toy", "cap": None},
            "bench_other.ToyFast": {"template": "toy/fast", "problem": "minimization/toy", "cap": None},
        },
    )
    _asv_track(tmp_path, "bench_toy.ToyFast", [12.0, 22.0], commit=head)

    problems = board.load_all(tmp_path / "problems")
    templates = {item["id"]: item for item in board.list_templates(tmp_path)}
    (row,), _, _ = board._asv_rows(tmp_path, problems, templates)
    assert row["commit"] == OTHER
    assert row["note"].endswith("code pin is the client build the benchmark module checks")
    assert board._registry_match(row, board._registry(tmp_path))

    (tmp_path / "results" / "asv").rename(tmp_path / "asv-toy")
    _asv_track(tmp_path, "bench_other.ToyFast", [12.0, 22.0], commit=head)
    (row,), _, _ = board._asv_rows(tmp_path, problems, templates)
    assert row["commit"] == PIN
    assert row["note"] == "asv track_force_calls"


def test_a_missing_asv_commit_is_not_pinned_from_the_working_tree(tmp_path: Path):
    import subprocess

    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    _asv_track(tmp_path, "bench_rgmin.RgminLj38Lbfgs", [10.0, 20.0], commit="d" * 40)
    with pytest.raises(MissingAsvCommit, match="not in this checkout"):
        build_board(tmp_path)


def test_a_one_start_asv_track_stays_out_of_the_ranked_mean(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=10000)
    problem = tmp_path / "problems" / "minimization" / "toy.toml"
    text = problem.read_text(encoding="utf-8").replace('id = "minimization/toy"', 'id = "minimization/lj38"')
    text = text.replace('problem = "toy"', 'problem = "lj38"')
    problem.write_text(text, encoding="utf-8")
    template = tmp_path / "templates" / "rgmin" / "lj38-lbfgs.toml"
    template.parent.mkdir(parents=True)
    template.write_text(
        "\n".join(
            [
                'id = "rgmin/lj38-lbfgs"',
                'engine = "rgmin"',
                'problem = "minimization/lj38"',
                'code = "rgmin"',
                'code_version = "0.4.1"',
                f'commit = "{PIN}"',
                "",
            ]
        ),
        encoding="utf-8",
    )
    _dat(
        tmp_path,
        "rgmin-lj38",
        PIN,
        template="rgmin/lj38-lbfgs",
        version="0.4.0",
        code="rgmin",
        problem="minimization/lj38",
    )
    _starts(tmp_path, "rgmin-lj38", [_row(10, True, "0"), _row(20, True, "1")])
    _asv_track(tmp_path, "bench_rgmin.RgminLj38Lbfgs", [100.0])

    problem_rows = build_board(tmp_path)["problems"]["minimization/lj38"]
    assert len(problem_rows["ranked"]) == 1
    assert problem_rows["ranked"][0]["n"] == 2
    assert problem_rows["ranked"][0]["mean_calls"] == 15
    assert problem_rows["ranked"][0]["code_version"] == "0.4.0"
    assert problem_rows["ranked"][0]["source"] == "campaign"
    smoke = problem_rows["short"]
    assert len(smoke) == 1
    assert smoke[0]["n"] == 1
    assert smoke[0]["mean_calls"] == 100
    assert smoke[0]["code_version"] == "0.4.1"
    assert smoke[0]["short_reason"] == "scored 1 of 2 starts"


def test_shipped_band_starts_share_one_call_unit():
    import statistics

    from optbench.problems import load_all
    from optbench.score import normalize_start

    root = Path(__file__).resolve().parents[1]
    problems = load_all(root / "problems")
    campaign = root / "results" / "campaign"

    ase_path = campaign / "ase-3.29.0-neb-pt-heptamer-default.starts.jsonl"
    ase_rows = [json.loads(line) for line in ase_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    ase_min = next(row for row in ase_rows if row["start"] == "min01")
    ase_norm = normalize_start(ase_min, 8)
    assert ase_min["force_calls"] == 378
    assert ase_norm["force_calls"] == ase_min["force_calls"]
    assert ase_norm["per_image"] == ase_min["force_calls"] / 8
    assert ase_norm["call_unit"] == "total"
    dat_fields = {}
    for line in (campaign / "ase-3.29.0-neb-pt-heptamer-default.dat").read_text(encoding="utf-8").splitlines():
        parts = line.split(None, 1)
        if len(parts) == 2 and parts[0] not in dat_fields:
            dat_fields[parts[0]] = parts[1]
    start_mean = statistics.fmean(normalize_start(row, 8)["force_calls"] for row in ase_rows)
    assert start_mean > float(dat_fields["force_calls"]) * 2
    assert abs(start_mean - float(dat_fields["force_calls_raw"])) < 1

    eon_path = campaign / "eon-main-neb-pt-lbfgs.starts"
    eon_rows = [json.loads(line) for line in eon_path.read_text(encoding="utf-8").splitlines() if line.strip()]
    eon_min = next(row for row in eon_rows if row["geometry"] == "min01")
    eon_norm = normalize_start(eon_min, 8)
    assert eon_norm["force_calls"] == eon_min["raw"]
    assert eon_norm["per_image"] == eon_min["force_calls"]
    assert eon_norm["call_unit"] == "total"
    assert eon_min["raw"] == 288
    assert eon_min["force_calls"] == 36

    de_path = campaign / "ase-3.29.0-de-lj38-default.starts.jsonl"
    de_row = json.loads(de_path.read_text(encoding="utf-8").splitlines()[0])
    de_norm = normalize_start(de_row, 5)
    assert de_row["force_calls"] == 2500
    assert de_norm["force_calls"] == de_row["force_calls"]
    assert de_norm["per_image"] == de_row["force_calls"] / 5
    assert de_norm["call_unit"] == "total"

    seen_images: dict[str, int] = {}
    for path in sorted(campaign.iterdir()):
        name = path.name
        if name.endswith(".starts.jsonl"):
            stem = name[: -len(".starts.jsonl")]
        elif name.endswith(".starts"):
            stem = name[: -len(".starts")]
        else:
            continue
        dat = campaign / f"{stem}.dat"
        if not dat.is_file():
            continue
        fields = {}
        for line in dat.read_text(encoding="utf-8").splitlines():
            parts = line.split(None, 1)
            if len(parts) == 2 and parts[0] not in fields:
                fields[parts[0]] = parts[1]
        problem_id = fields.get("problem", "")
        if not problem_id.startswith(("neb/", "double-ended-saddle-search/")):
            continue
        images = int((problems[problem_id].get("band") or {})["interior_images"])
        previous = seen_images.setdefault(problem_id, images)
        assert previous == images
        for raw in (json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()):
            norm = normalize_start(raw, images)
            assert norm["call_unit"] == "total"
            if raw.get("count_key") == "force_calls_neb":
                assert norm["force_calls"] == float(raw["raw"])
            elif raw.get("force_calls") is not None:
                assert norm["force_calls"] == float(raw["force_calls"])
            if norm["force_calls"]:
                assert abs(norm["force_calls"] / norm["per_image"] - images) < 1e-9


def test_the_current_ase_benchmark_records_the_band_total():
    import subprocess

    root = Path(__file__).resolve().parents[1]
    current = (root / "benchmarks" / "bench_ase_sella.py").read_text(encoding="utf-8")
    assert 'float(record["force_calls"]) / images' not in current
    old = subprocess.check_output(
        [
            "git",
            "-C",
            str(root),
            "show",
            "192ca24b7e1175c4caec597d75f919763e0334ce:benchmarks/bench_ase_sella.py",
        ],
        text=True,
    )
    assert 'float(record["force_calls"]) / images' in old


def _hessian_problem(root: Path) -> None:
    path = root / "problems" / "minimization" / "hessian.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\n".join(
            [
                'id = "minimization/hessian"',
                'title = "Hessian toy"',
                'suite = "minimization"',
                'problem = "hessian"',
                'contract = "stated"',
                "",
                "[sample]",
                "starts = 2",
                "",
                "[convergence]",
                "force_norm = 0.01",
                "max_force_calls = 10000",
                "",
                "[metrics]",
                'required = ["force_calls"]',
                "",
                "[scoring.v2]",
                'success = "harness force calls under the cap, the force norm at the stop, and vibrational Hessian index 0"',
                "",
            ]
        ),
        encoding="utf-8",
    )


def _ase_template(root: Path, template_id: str, algorithm: str) -> None:
    path = root / "templates" / f"{template_id}.toml"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\n".join(
            [
                f'id = "{template_id}"',
                'engine = "ase"',
                'code = "ASE"',
                'code_version = "3.29.0"',
                f'commit = "{PIN}"',
                f'algorithm = "{algorithm}"',
                'problem = "minimization/hessian"',
                'tuning = "default"',
                "",
            ]
        ),
        encoding="utf-8",
    )


def test_a_campaign_row_without_a_hessian_index_loses_to_asv(tmp_path: Path):
    """A success with no index loses. BFGS and LBFGS stay on cost."""
    _hessian_problem(tmp_path)
    _registry(tmp_path)
    methods = {
        "FIRE": ("ase/lj38-fire-default", "bench_ase_sella.AseLj38FireDefault"),
        "BFGS": ("ase/lj38-bfgs-default", "bench_ase_sella.AseLj38BfgsDefault"),
        "LBFGS": ("ase/lj38-lbfgs-default", "bench_ase_sella.AseLj38LbfgsDefault"),
    }
    for algorithm, (template_id, _prefix) in methods.items():
        _ase_template(tmp_path, template_id, algorithm)
        _dat(
            tmp_path,
            template_id.replace("/", "-"),
            PIN,
            template=template_id,
            version="3.29.0",
            code="ASE",
            problem="minimization/hessian",
        )
    # FIRE: the campaign file is cheaper and stores no index.
    _starts(
        tmp_path,
        "ase-lj38-fire-default",
        [_row(1, True, "0"), _row(1, True, "1")],
    )
    _asv_track(tmp_path, methods["FIRE"][1], [4.0, 4.0], commit="c" * 40, wrong=[False, True])
    # BFGS: the asv row is already cheaper, and the campaign file has no index.
    _starts(
        tmp_path,
        "ase-lj38-bfgs-default",
        [_row(8000, True, "0"), _row(8000, True, "1")],
    )
    _asv_track(tmp_path, methods["BFGS"][1], [100.0, 100.0], commit="d" * 40)
    # LBFGS: the campaign file recorded the index and stays cheaper.
    indexed = [_row(50, True, "0"), _row(50, True, "1")]
    for record in indexed:
        record["hessian_index"] = 0
    _starts(tmp_path, "ase-lj38-lbfgs-default", indexed)
    _asv_track(tmp_path, methods["LBFGS"][1], [200.0, 200.0], commit="e" * 40)

    ranked = build_board(tmp_path)["problems"]["minimization/hessian"]["ranked"]
    by_method = {row["method"]: row for row in ranked}
    assert set(by_method) == {"FIRE", "BFGS", "LBFGS"}
    assert by_method["FIRE"]["source"] == "asv"
    assert by_method["FIRE"]["par2_mean"] == (4 + 20000) / 2
    assert by_method["FIRE"]["failures"]["wrong_stationary"] == 1
    assert by_method["BFGS"]["source"] == "asv"
    assert by_method["BFGS"]["par2_mean"] == 100
    assert by_method["LBFGS"]["source"] == "campaign"
    assert by_method["LBFGS"]["par2_mean"] == 50
    campaign = tmp_path / "results" / "campaign"
    assert (campaign / "ase-lj38-fire-default.starts.jsonl").is_file()
    assert (campaign / "ase-lj38-bfgs-default.starts.jsonl").is_file()
    assert (campaign / "ase-lj38-lbfgs-default.starts.jsonl").is_file()


def _git(root: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True, check=True).stdout


def _checkout(root: Path) -> None:
    _problem(root, starts=2, cap=100)
    _template(root, "toy/cheap")
    _template(root, "toy/dear")
    _registry(root)
    _dat(root, "cheap", PIN, template="toy/cheap")
    _dat(root, "dear", PIN, template="toy/dear")
    _starts(root, "cheap", [_row(2, True, "cluster_0000.con"), _row(2, True, "cluster_0001.con")])
    _starts(root, "dear", [_row(4, True, "0"), _row(4, True, "1")])
    site = root / "docs" / "source" / "_static" / "board"
    site.mkdir(parents=True)
    for name in ("minimization-toy-profile.svg", "minimization-toy-cost.svg"):
        (site / name).write_text("tracked\n", encoding="utf-8")
    include = root / "docs" / "include" / "v2-board.org"
    include.parent.mkdir(parents=True)
    include.write_text("tracked\n", encoding="utf-8")
    _git(root, "init", "-q")
    _git(root, "add", "-A")
    _git(root, "-c", "user.name=t", "-c", "user.email=t@t", "commit", "-q", "-m", "toy")


def test_board_output_leaves_the_checkout_clean(tmp_path: Path):
    root = tmp_path / "checkout"
    output = tmp_path / "out"
    _checkout(root)
    subprocess.run(
        [sys.executable, "-m", "optbench", "board", "--root", str(root), "--output", str(output)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert _git(root, "status", "--porcelain", "--untracked-files=all") == ""
    assert (output / "index.json").is_file()
    assert (output / "plots" / "minimization-toy-profile.svg").read_text(encoding="utf-8") != "tracked\n"
    assert "PAR-2" in (output / "v2-board.org").read_text(encoding="utf-8")


def test_board_render_redraws_thumbnails_from_the_saved_rows(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=100)
    _template(tmp_path, "toy/cheap")
    _template(tmp_path, "toy/dear")
    _registry(tmp_path)
    _dat(tmp_path, "cheap", PIN, template="toy/cheap")
    _dat(tmp_path, "dear", PIN, template="toy/dear")
    _starts(tmp_path, "cheap", [_row(2, True, "0"), _row(2, True, "1")])
    _starts(tmp_path, "dear", [_row(4, True, "0"), _row(4, True, "1")])
    write_board(tmp_path, tmp_path / "results" / "board")
    index = tmp_path / "results" / "board" / "index.json"
    saved = index.read_bytes()
    plots = tmp_path / "results" / "board" / "plots"
    site = tmp_path / "docs" / "source" / "_static" / "board"
    assert (site / "suite-minimization.svg").is_file()
    assert (site / "minimization-toy-cost.svg").read_bytes() != (plots / "minimization-toy-cost.svg").read_bytes()
    for directory in (plots, site):
        for path in directory.glob("*"):
            if path.suffix in {".png", ".webp"}:
                path.unlink()
    stale = plots / "removed-cost.png"
    stale.write_bytes(b"stale")

    written = render_board_plots(tmp_path)

    assert index.read_bytes() == saved
    assert not stale.exists()
    assert (plots / "minimization-toy-profile.png").stat().st_size > 0
    assert (plots / "minimization-toy-cost.webp").read_bytes().startswith(b"RIFF")
    assert (site / "minimization-toy-profile.webp").read_bytes().startswith(b"RIFF")
    assert (site / "suite-minimization.png").stat().st_size > 0
    assert any(path.endswith("minimization-toy-cost.png") for path in written)
    other = tmp_path / "elsewhere"
    render_board_plots(tmp_path, other)
    assert (other / "minimization-toy-cost.png").stat().st_size > 0
    assert not (other / "suite-minimization.png").exists()


def test_board_render_command_reads_the_saved_rows(tmp_path: Path):
    _problem(tmp_path, starts=2, cap=100)
    _template(tmp_path)
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN)
    _starts(tmp_path, "toy-fast", [_row(2, True, "0"), _row(2, True, "1")])
    write_board(tmp_path, tmp_path / "results" / "board")
    index = tmp_path / "results" / "board" / "index.json"
    saved = index.read_bytes()
    plots = tmp_path / "results" / "board" / "plots"
    for path in plots.glob("*.png"):
        path.unlink()
    subprocess.run(
        [sys.executable, "-m", "optbench", "board", "render", "--root", str(tmp_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    assert index.read_bytes() == saved
    assert (plots / "minimization-toy-cost.png").stat().st_size > 0


def test_the_default_output_still_updates_the_board_page(tmp_path: Path):
    root = tmp_path / "checkout"
    _checkout(root)
    subprocess.run(
        [sys.executable, "-m", "optbench", "board", "--root", str(root)],
        cwd=root,
        capture_output=True,
        text=True,
        check=True,
    )
    changed = set(_git(root, "status", "--porcelain", "--untracked-files=all").split())
    assert "docs/include/v2-board.org" in changed
    assert "docs/source/_static/board/minimization-toy-profile.svg" in changed
    assert not (root / "results" / "board" / "v2-board.org").exists()


def test_initializations_are_the_full_set(tmp_path: Path):
    _problem(tmp_path, starts=4)
    path = tmp_path / "problems" / "minimization" / "toy.toml"
    path.write_text(path.read_text(encoding="utf-8").replace("starts = 4", "initializations = 4"), encoding="utf-8")
    _template(tmp_path)
    _registry(tmp_path)
    _dat(tmp_path, "toy-fast", PIN)
    _starts(tmp_path, "toy-fast", [_row(3, True, "0"), _row(4, True, "1")])

    problem = build_board(tmp_path)["problems"]["minimization/toy"]
    assert problem["full_n"] == 4
    assert problem["ranked"] == []
    assert problem["short"][0]["short_reason"] == "scored 2 of 4 starts"


def _lj38_asv_problem(root: Path) -> None:
    _problem(root, starts=1000, cap=10000)
    problem = root / "problems" / "minimization" / "toy.toml"
    text = problem.read_text(encoding="utf-8").replace('id = "minimization/toy"', 'id = "minimization/lj38"')
    text = text.replace('problem = "toy"', 'problem = "lj38"')
    text = text.replace('title = "Toy"', 'title = "Lennard-Jones 38 clusters"')
    problem.write_text(text, encoding="utf-8")
    template = root / "templates" / "eon-client" / "lbfgs-m20.toml"
    template.parent.mkdir(parents=True)
    template.write_text(
        "\n".join(
            [
                'id = "eon-client/lbfgs-m20"',
                'engine = "eon"',
                'problem = "minimization/lj38"',
                'code = "eOn"',
                'code_version = "3.5.0"',
                f'commit = "{PIN}"',
                "",
            ]
        ),
        encoding="utf-8",
    )


def _reverse_directory_walk(monkeypatch) -> None:
    real = os.walk

    def reversed_files(top, topdown=True, onerror=None, followlinks=False):
        for dirpath, dirnames, filenames in real(top, topdown, onerror, followlinks):
            yield dirpath, dirnames, sorted(filenames, reverse=True)

    monkeypatch.setattr(os, "walk", reversed_files)


def test_short_asv_rows_follow_cost_not_directory_order(tmp_path: Path, monkeypatch):
    _lj38_asv_problem(tmp_path)
    _asv_track(tmp_path, "bench_lj38.Lj38EonLbfgsM20", [1.0], commit="a" * 40)
    _asv_track(tmp_path, "bench_lj38.Lj38EonLbfgsM20", [9.0], commit="f" * 40)
    _reverse_directory_walk(monkeypatch)

    short = build_board(tmp_path)["problems"]["minimization/lj38"]["short"]
    assert [row["par2_mean"] for row in short] == [1.0, 9.0]


def test_unmapped_asv_rows_follow_the_entry_name(tmp_path: Path, monkeypatch):
    machine = tmp_path / "results" / "asv" / "testbox"
    machine.mkdir(parents=True)
    (machine / "machine.json").write_text(
        json.dumps({"machine": "testbox", "version": 1}) + "\n",
        encoding="utf-8",
    )

    def write(commit: str, entry: str) -> None:
        params = [["'0'"]]
        tracks = {"track_force_calls": [1.0], "track_success": [1.0]}
        for failure in ("cap", "wrong_stationary", "divergence", "crash"):
            tracks[f"track_failure_{failure}"] = [0.0]
        columns = ["result", "params", "version", "started_at", "duration"]
        results = {f"{entry}.{key}": [value, params, "v", 0, 0.1] for key, value in tracks.items()}
        payload = {
            "commit_hash": commit,
            "env_name": "py",
            "date": 1,
            "params": {"machine": "testbox"},
            "python": "3.12",
            "requirements": {},
            "env_vars": {},
            "result_columns": columns,
            "results": results,
            "durations": {},
            "version": 2,
        }
        (machine / f"{commit[:8]}-py.json").write_text(json.dumps(payload), encoding="utf-8")

    write("f" * 40, "zzz.Zed")
    write("a" * 40, "aaa.Aye")
    _reverse_directory_walk(monkeypatch)

    entries = [row["entry"] for row in build_board(tmp_path)["unmapped"]]
    assert entries == ["aaa.Aye", "zzz.Zed"]


def test_a_repeated_tuned_version_is_one_row_and_another_version_stays():
    from optbench.board import _collapse_repeated_tuned

    current = "f15726f1c7983b3656c5dbc2f812e2394e144500"
    older = "24236559f3815847cac89ba0a7be634ce0beb4a9"
    repeat = "9a2e7ff11fa65826f9e847856bee10d3d70b7156"
    registry = [{"id": "rgmin", "name": "rgmin", "commit": current}]

    def tuned(version: str, commit: str, path: str, hessian: float, **extra: object) -> dict:
        row = {
            "problem": "minimization/morse-bulk",
            "template": "rgmin/morse-newton-tuned",
            "code": "rgmin",
            "code_version": version,
            "commit": commit,
            "tuning": "tuned",
            "source": "asv",
            "par2_mean": 8.35,
            "n": 100,
            "nfailed": 0,
            "mean_calls": 8.35,
            "median_calls": 9.0,
            "min_calls": 4.0,
            "max_calls": 13.0,
            "cap": 10000,
            "hessian_calls": hessian,
            "path": path,
        }
        row.update(extra)
        return row

    campaign = {
        "problem": "neb/Pt-heptamer",
        "template": "rgsaddle/oci-neb-lbfgs",
        "code": "rgsaddle",
        "code_version": "0.2.2",
        "commit": "2" * 40,
        "tuning": "tuned",
        "source": "campaign",
        "par2_mean": 121.3,
        "n": 13,
        "nfailed": 0,
        "mean_calls": 121.3,
        "median_calls": 126.0,
        "min_calls": 90.0,
        "max_calls": 139.0,
        "cap": 10000,
        "hessian_calls": 0.0,
        "path": "results/campaign/rgsaddle-oci-neb.dat",
    }
    tracked = {
        **campaign,
        "source": "asv",
        "par2_mean": 345.5,
        "mean_calls": 345.5,
        "path": "results/asv/" + "c" * 40,
    }
    rows = [
        tuned("0.4.1", current, "results/asv/" + "a" * 40, 0.0),
        tuned("0.4.1", repeat, "results/asv/" + "b" * 40, 7.35),
        tuned(
            "0.4.0",
            older,
            "results/asv/36a3ba9c84c6b901b3d643aa584a2438488c1dd0",
            7.35,
        ),
        tuned("0.4.1", current, "results/asv/" + "d" * 40, 0.0, par2_mean=9.0, mean_calls=9.0),
        campaign,
        tracked,
    ]

    merged = _collapse_repeated_tuned(rows, registry)
    newton = [row for row in merged if row["template"] == "rgmin/morse-newton-tuned"]
    found = sorted(
        (row["code_version"], row["par2_mean"], row["hessian_calls"]) for row in newton
    )
    assert found == [
        ("0.4.0", 8.35, 7.35),
        ("0.4.1", 8.35, 7.35),
        ("0.4.1", 9.0, 0.0),
    ]
    same = next(
        row for row in newton if row["code_version"] == "0.4.1" and row["par2_mean"] == 8.35
    )
    assert same["tuning"] == "tuned"
    assert "results/asv/" + "a" * 40 in same["path"]
    assert "results/asv/" + "b" * 40 in same["path"]
    assert "36a3ba9c84c6b901b3d643aa584a2438488c1dd0" not in same["path"]
    kept = next(row for row in newton if row["code_version"] == "0.4.0")
    assert kept["path"].endswith("36a3ba9c84c6b901b3d643aa584a2438488c1dd0")
    assert kept["hessian_calls"] == 7.35
    oci = [row for row in merged if row["template"] == "rgsaddle/oci-neb-lbfgs"]
    assert sorted(row["par2_mean"] for row in oci) == [121.3, 345.5]
    assert {row["source"] for row in oci} == {"campaign", "asv"}


def test_a_tuned_fold_needs_the_same_starts_and_the_same_stored_setting(
    tmp_path: Path, monkeypatch
):
    from optbench import board

    def tuned(asv_commit: str, profile: list[tuple[str, float]]) -> dict:
        return {
            "problem": "minimization/toy",
            "template": "toy/fast-tuned",
            "code": "toy",
            "code_version": "1.0",
            "commit": PIN,
            "tuning": "tuned",
            "source": "asv",
            "par2_mean": 15.0,
            "n": 2,
            "nfailed": 0,
            "mean_calls": 15.0,
            "median_calls": 15.0,
            "min_calls": 10.0,
            "max_calls": 20.0,
            "cap": 100,
            "hessian_calls": 0.0,
            "path": f"results/asv/{asv_commit}",
            "asv_commit": asv_commit,
            "_profile": profile,
        }

    same = [("0", 10.0), ("1", 20.0)]
    swapped = [("0", 20.0), ("1", 10.0)]
    rows = [tuned("a" * 40, same), tuned("b" * 40, same), tuned("c" * 40, swapped)]
    merged = board._collapse_repeated_tuned(rows, [])
    assert sorted(len(row["path"].split("; ")) for row in merged) == [1, 2]

    steps = {"a" * 40: 0.1, "b" * 40: 0.2}

    def stored(_root, row, _templates):
        return {"id": row["template"], "toy": {"maxstep": steps[row["asv_commit"]]}}

    monkeypatch.setattr(board, "_stored_template", stored)
    apart = board._collapse_repeated_tuned(rows[:2], [], tmp_path, {})
    assert len(apart) == 2


def test_build_board_keeps_a_distinct_tuned_series(tmp_path: Path, monkeypatch):
    """Two tuned asv copies with one summary stay apart when the starts differ."""
    from optbench import board

    def layout(root: Path, calls: list[list[float]]) -> None:
        _problem(root, starts=2, cap=100)
        _template(root, "toy/fast-tuned")
        path = root / "templates" / "toy" / "fast-tuned.toml"
        text = path.read_text(encoding="utf-8").replace('tuning = "default"', 'tuning = "tuned"')
        path.write_text(text + 'algorithm = "FAST"\n', encoding="utf-8")
        _registry(root)
        for commit, sample in zip(("c" * 40, "d" * 40), calls, strict=True):
            _asv_track(root, "bench_toy.ToyFastTuned", sample, commit=commit)

    monkeypatch.setattr(
        board,
        "_benchmark_index",
        lambda: {
            "bench_toy.ToyFastTuned": {
                "template": "toy/fast-tuned",
                "problem": "minimization/toy",
                "cap": None,
            }
        },
    )
    swapped = tmp_path / "swapped"
    layout(swapped, [[10.0, 20.0], [20.0, 10.0]])
    document = board.build_board(swapped)
    ranked = document["problems"]["minimization/toy"]["ranked"]
    assert len(ranked) == 2
    assert {row["tuning"] for row in ranked} == {"tuned"}
    assert len({row["label"] for row in ranked}) == 2
    assert board.rank_violations(document) == []

    repeated = tmp_path / "repeated"
    layout(repeated, [[10.0, 20.0], [10.0, 20.0]])
    folded = board.build_board(repeated)["problems"]["minimization/toy"]["ranked"]
    assert len(folded) == 1
    assert folded[0]["tuning"] == "tuned"
    assert "results/asv/" + "c" * 40 in folded[0]["path"]
    assert "results/asv/" + "d" * 40 in folded[0]["path"]


def test_build_board_keeps_a_distinct_tuned_setting(tmp_path: Path, monkeypatch):
    """One series stays two rows when the stored template settings differ."""
    from optbench import board

    _problem(tmp_path, starts=2, cap=100)
    _template(tmp_path, "toy/fast-tuned")
    path = tmp_path / "templates" / "toy" / "fast-tuned.toml"
    text = path.read_text(encoding="utf-8").replace('tuning = "default"', 'tuning = "tuned"')
    path.write_text(text + 'algorithm = "FAST"\n', encoding="utf-8")
    _registry(tmp_path)
    _asv_track(tmp_path, "bench_toy.ToyFastTuned", [10.0, 20.0], commit="c" * 40)
    _asv_track(tmp_path, "bench_toy.ToyFastTuned", [10.0, 20.0], commit="d" * 40)
    monkeypatch.setattr(
        board,
        "_benchmark_index",
        lambda: {
            "bench_toy.ToyFastTuned": {
                "template": "toy/fast-tuned",
                "problem": "minimization/toy",
                "cap": None,
            }
        },
    )

    def stored(_root, row, _templates):
        step = 0.1 if str(row.get("asv_commit") or "").startswith("c") else 0.2
        return {"id": row.get("template"), "toy": {"maxstep": step}}

    monkeypatch.setattr(board, "_stored_template", stored)
    document = board.build_board(tmp_path)
    ranked = document["problems"]["minimization/toy"]["ranked"]
    assert len(ranked) == 2
    assert {row["tuning"] for row in ranked} == {"tuned"}
    assert board.rank_violations(document) == []


def test_an_older_tuned_asv_commit_keeps_its_stored_version(tmp_path: Path, monkeypatch):
    import subprocess

    from optbench import board

    _problem(tmp_path, starts=2, cap=10000)
    problem = tmp_path / "problems" / "minimization" / "toy.toml"
    text = problem.read_text(encoding="utf-8")
    text = text.replace('id = "minimization/toy"', 'id = "minimization/morse-bulk"')
    text = text.replace('problem = "toy"', 'problem = "morse-bulk"')
    problem.write_text(text, encoding="utf-8")
    template = tmp_path / "templates" / "rgmin" / "morse-newton-tuned.toml"
    template.parent.mkdir(parents=True)

    def write_template(version: str) -> None:
        template.write_text(
            "\n".join(
                [
                    'id = "rgmin/morse-newton-tuned"',
                    'engine = "rgmin"',
                    'problem = "minimization/morse-bulk"',
                    'code = "rgmin"',
                    f'code_version = "{version}"',
                    f'commit = "{PIN}"',
                    'algorithm = "NEWTON"',
                    'tuning = "tuned"',
                    "",
                ]
            ),
            encoding="utf-8",
        )

    git = [
        "git",
        "-C",
        str(tmp_path),
        "-c",
        "user.name=Board Test",
        "-c",
        "user.email=board@example.invalid",
    ]
    subprocess.run([*git, "init", "-q"], check=True)
    write_template("0.4.0")
    subprocess.run([*git, "add", "templates"], check=True)
    subprocess.run([*git, "commit", "-q", "-m", "pin 0.4.0"], check=True)
    old = subprocess.run(
        [*git, "rev-parse", "HEAD"], check=True, capture_output=True, text=True
    ).stdout.strip()
    write_template("0.4.1")
    subprocess.run([*git, "add", "templates"], check=True)
    subprocess.run([*git, "commit", "-q", "-m", "pin 0.4.1"], check=True)
    newer = subprocess.run(
        [*git, "rev-parse", "HEAD"], check=True, capture_output=True, text=True
    ).stdout.strip()
    (tmp_path / "note.txt").write_text("again\n", encoding="utf-8")
    subprocess.run([*git, "add", "note.txt"], check=True)
    subprocess.run([*git, "commit", "-q", "-m", "repeat 0.4.1"], check=True)
    repeat = subprocess.run(
        [*git, "rev-parse", "HEAD"], check=True, capture_output=True, text=True
    ).stdout.strip()
    monkeypatch.setattr(
        board,
        "_benchmark_index",
        lambda: {
            "bench_rgmin.RgminMorseNewtonTuned": {
                "template": "rgmin/morse-newton-tuned",
                "problem": "minimization/morse-bulk",
                "cap": None,
            }
        },
    )
    _asv_track(tmp_path, "bench_rgmin.RgminMorseNewtonTuned", [4.0, 8.0], commit=old)
    _asv_track(tmp_path, "bench_rgmin.RgminMorseNewtonTuned", [4.0, 8.0], commit=newer)
    _asv_track(tmp_path, "bench_rgmin.RgminMorseNewtonTuned", [4.0, 8.0], commit=repeat)

    ranked = build_board(tmp_path)["problems"]["minimization/morse-bulk"]["ranked"]
    found = sorted((row["code_version"], row["tuning"]) for row in ranked)
    assert found == [("0.4.0", "tuned"), ("0.4.1", "tuned")]
    current = next(row for row in ranked if row["code_version"] == "0.4.1")
    assert old not in current["path"]
    assert newer in current["path"]
    assert repeat in current["path"]
    stored = next(row for row in ranked if row["code_version"] == "0.4.0")
    assert stored["path"] == f"results/asv/{old}"


def test_a_tuned_asv_row_ranks_like_its_default_when_both_templates_set_ranked_false(
    tmp_path: Path, monkeypatch
):
    from optbench import board

    _problem(tmp_path, starts=2, cap=10000)
    _registry(tmp_path)
    for name, tuning in (("search-default", "default"), ("search-tuned", "tuned")):
        _template(tmp_path, f"toy/{name}")
        path = tmp_path / "templates" / "toy" / f"{name}.toml"
        text = path.read_text(encoding="utf-8")
        text = text.replace('tuning = "default"', f'tuning = "{tuning}"')
        path.write_text(text + "ranked = false\n", encoding="utf-8")
    index = {
        f"bench_toy.ToySearch{word}": {
            "template": f"toy/search-{word.lower()}",
            "problem": "minimization/toy",
            "cap": None,
        }
        for word in ("Default", "Tuned")
    }
    monkeypatch.setattr(board, "_benchmark_index", lambda: index)
    _asv_track(tmp_path, "bench_toy.ToySearchDefault", [10.0, 20.0], commit="d" * 40)
    _asv_track(tmp_path, "bench_toy.ToySearchTuned", [8.0, 16.0], commit="e" * 40)

    document = build_board(tmp_path)
    ranked = document["problems"]["minimization/toy"]["ranked"]
    assert sorted((row["template"], row["tuning"]) for row in ranked) == [
        ("toy/search-default", "default"),
        ("toy/search-tuned", "tuned"),
    ]
    assert not [row for row in document["short"] if row.get("template") == "toy/search-tuned"]


def test_shared_tuned_labels_name_the_build_and_the_memory(tmp_path: Path):
    from optbench.board import _distinguish_shared_labels, rank_violations

    def row(template: str, commit: str, label: str, cost: float) -> dict:
        return {
            "problem": "minimization/lj38",
            "template": template,
            "code": "rgmin",
            "code_version": "0.4.1",
            "commit": commit,
            "tuning": "tuned",
            "label": label,
            "method": "LBFGS",
            "par2_mean": cost,
        }

    pinned = "f15726f1c7983b3656c5dbc2f812e2394e144500"
    older = "c0db2b8d333c557251635cb8bb7b3d81f0088a71"
    shipped = "The shipped L-BFGS memory is 10."
    templates = {
        "rgmin/lj38-lbfgs-m100-tuned": {
            "id": "rgmin/lj38-lbfgs-m100-tuned",
            "note": shipped,
            "rgmin": {"method": "lbfgs", "memory": 100},
        },
        "rgmin/lj38-lbfgs-tuned": {
            "id": "rgmin/lj38-lbfgs-tuned",
            "note": "",
            "rgmin": {"method": "lbfgs"},
        },
    }
    memory = [
        row("rgmin/lj38-lbfgs-m100-tuned", pinned, "rgmin (0.4.1) · LBFGS", 197.228),
        row("rgmin/lj38-lbfgs-tuned", pinned, "rgmin (0.4.1) · LBFGS", 294.105),
    ]
    builds = [
        row("rgsaddle/oci-neb-lbfgs", "2db34b42" + "0" * 32, "rgsaddle (0.2.2) · OCI-NEB", 182.16),
        row("rgsaddle/oci-neb-lbfgs", older, "rgsaddle (0.2.2) · OCI-NEB", 1230.8),
    ]
    for item in builds:
        item["code"] = "rgsaddle"
        item["problem"] = "double-ended-saddle-search/lj38"
        item["method"] = "OCI-NEB"
        item["code_version"] = "0.2.2"
    stock = row("rgmin/lj38-lbfgs", pinned, "rgmin (0.4.1) · LBFGS", 300.0)
    stock["tuning"] = "default"
    rows = memory + builds + [stock]

    _distinguish_shared_labels(tmp_path, rows, templates)

    assert [item["label"] for item in memory] == [
        "rgmin (0.4.1) · LBFGS memory 100",
        "rgmin (0.4.1) · LBFGS memory 10",
    ]
    assert [item["label"] for item in builds] == [
        "rgsaddle (0.2.2 2db34b42) · OCI-NEB",
        "rgsaddle (0.2.2 c0db2b8d) · OCI-NEB",
    ]
    assert stock["label"] == "rgmin (0.4.1) · LBFGS"
    assert [item["tuning"] for item in memory + builds] == ["tuned"] * 4
    assert [item["par2_mean"] for item in memory + builds] == [197.228, 294.105, 182.16, 1230.8]

    document = {"problems": {"minimization/lj38": {"id": "minimization/lj38", "ranked": rows}}}
    assert rank_violations(document) == []
    memory[1]["label"] = memory[0]["label"]
    assert rank_violations(document) == [
        "shared label minimization/lj38 rgmin (0.4.1) · LBFGS memory 100 tuned"
    ]


def test_a_tuned_row_takes_a_stored_hessian_count_only_from_its_own_method():
    from optbench.board import _restore_stored_hessian

    profile = [("0", 4.0), ("1", 13.0)]

    def row(template: str, method: str, tuning: str, hessian: float) -> dict:
        return {
            "problem": "minimization/morse-bulk",
            "template": template,
            "code": "rgmin",
            "code_version": "0.4.1",
            "method": method,
            "tuning": tuning,
            "hessian_calls": hessian,
            "_profile": list(profile),
        }

    stock = row("rgmin/morse-newton", "NEWTON", "default", 7.35)
    newton = row("rgmin/morse-newton-tuned", "NEWTON", "tuned", 0.0)
    dogleg = row("rgmin/morse-dogleg-tuned", "DOGLEG", "tuned", 0.0)
    _restore_stored_hessian([stock, newton, dogleg])
    assert newton["hessian_calls"] == 7.35
    assert dogleg["hessian_calls"] == 0.0
