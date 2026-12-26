"""Fail when a rendered results table disagrees with the v2 board."""

from __future__ import annotations

import html
from html.parser import HTMLParser
from pathlib import Path

from .board import (
    MissingAsvCommit,
    _registry,
    _show_per_image,
    board_rows,
    budget_per_image,
    build_board,
    difference_rows,
    difference_text,
    family_cells,
    headline_row,
    inferred_rows,
    ranked_cells,
    unit_per_image,
)
from .problems import load_all

STALE_CAPTIONS = (
    "Present runs. Fewer force calls first.",
    "Present sources. The cell is the record.",
    "Present codes. Fewer calls is to the left.",
)

def _check_family(label: str, table: dict, document: dict) -> list[str]:
    problem_id = table["attrs"].get("data-problem", "")
    family = table["attrs"].get("data-family", "")
    problem = (document.get("problems") or {}).get(problem_id)
    ranked = [
        row for row in (problem.get("ranked") or [] if problem else []) if str(row.get("family") or "") == family
    ]
    body = _ranked_body(table)
    if len(body) != len(ranked):
        return [f"{label} {problem_id} family {family} rows {len(body)} != board {len(ranked)}"]
    errors: list[str] = []
    for index, (got_row, board_row) in enumerate(zip(body, ranked), start=1):
        got = _cell_map(got_row)
        expected = dict(family_cells(board_row))
        for field, value in expected.items():
            if got.get(field) != value:
                errors.append(
                    f"{label} {problem_id} family {family} row {index} {field} is {got.get(field)!r}, board has {value!r}"
                )
    return errors


def _code_name(row: dict, registry: list[dict]) -> str:
    from .site_pages import code_page_name

    return code_page_name(row, registry)


def _check_code_rows(label: str, table: dict, document: dict) -> list[str]:
    from .families import tuning_text

    errors: list[str] = []
    for row in table["rows"]:
        problem_id = row["attrs"].get("data-problem", "")
        shown = row["attrs"].get("data-label", "")
        if not problem_id:
            continue
        problem = (document.get("problems") or {}).get(problem_id)
        ranked = board_rows(problem) if problem else []
        got = _cell_map(row)
        # Two measurements can share a label. The tuning cell tells a tuned
        # row from the stock row. The same label and tuning can still be two
        # stored measurements, so a row matches when every shown cell agrees.
        shown_tuning = got.get("tuning", "")
        candidates = [
            item
            for item in ranked
            if str(item.get("label") or "") == shown and tuning_text(item) == shown_tuning
        ]
        if not candidates:
            errors.append(f"{label} {problem_id} code row {shown!r} is not a ranked board row")
            continue
        board_row = next(
            (
                item
                for item in candidates
                if all(got.get(field) == value for field, value in ranked_cells(item, False))
            ),
            None,
        )
        if board_row is not None:
            continue
        board_row = candidates[0]
        expected = dict(ranked_cells(board_row, False))
        for field, value in expected.items():
            if got.get(field) != value:
                errors.append(
                    f"{label} {problem_id} {shown} {field} is {got.get(field)!r}, "
                    f"board has {value!r}"
                )
    return errors


class _Tables(HTMLParser):
    def __init__(self) -> None:
        super().__init__(convert_charrefs=True)
        self.tables: list[dict] = []
        self._table: dict | None = None
        self._row: dict | None = None
        self._cell: dict | None = None

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        attr = {key: value or "" for key, value in attrs}
        if tag == "table":
            self._table = {"attrs": attr, "rows": []}
        elif tag == "tr" and self._table is not None:
            self._row = {"attrs": attr, "cells": []}
        elif tag in {"td", "th"} and self._row is not None:
            self._cell = {"attrs": attr, "text": []}

    def handle_data(self, data: str) -> None:
        if self._cell is not None:
            self._cell["text"].append(data)

    def handle_endtag(self, tag: str) -> None:
        if tag in {"td", "th"} and self._cell is not None and self._row is not None:
            self._cell["text"] = "".join(self._cell["text"]).strip()
            self._row["cells"].append(self._cell)
            self._cell = None
        elif tag == "tr" and self._row is not None and self._table is not None:
            self._table["rows"].append(self._row)
            self._row = None
        elif tag == "table" and self._table is not None:
            self.tables.append(self._table)
            self._table = None


def _parse_tables(text: str) -> list[dict]:
    parser = _Tables()
    parser.feed(text)
    return parser.tables


def _cell_map(row: dict) -> dict[str, str]:
    found: dict[str, str] = {}
    for cell in row["cells"]:
        field = cell["attrs"].get("data-field")
        if field:
            found[field] = cell["text"]
    return found


def _ranked_body(table: dict) -> list[dict]:
    return [row for row in table["rows"] if _cell_map(row)]


def _check_ranked(label: str, table: dict, document: dict) -> list[str]:
    problem_id = table["attrs"].get("data-problem", "")
    problem = (document.get("problems") or {}).get(problem_id)
    ranked = list(problem.get("ranked") or []) if problem else []
    body = _ranked_body(table)
    if len(body) != len(ranked):
        return [f"{label} {problem_id} ranked rows {len(body)} != board {len(ranked)}"]
    per_image = _show_per_image(problem) if problem else False
    errors: list[str] = []
    for index, (got_row, board_row) in enumerate(zip(body, ranked), start=1):
        got = _cell_map(got_row)
        expected = dict(ranked_cells(board_row, per_image))
        for field, value in expected.items():
            if got.get(field) != value:
                errors.append(
                    f"{label} {problem_id} row {index} {field} is {got.get(field)!r}, board has {value!r}"
                )
    return errors


def _check_rows(where: str, table: dict, rows: list[dict], per_image: bool) -> list[str]:
    body = _ranked_body(table)
    if len(body) != len(rows):
        return [f"{where} rows {len(body)} != board {len(rows)}"]
    errors: list[str] = []
    for index, (got_row, board_row) in enumerate(zip(body, rows), start=1):
        got = _cell_map(got_row)
        for field, value in ranked_cells(board_row, per_image):
            if got.get(field) != value:
                errors.append(f"{where} row {index} {field} is {got.get(field)!r}, board has {value!r}")
    return errors


def _check_unit(label: str, table: dict, document: dict) -> list[str]:
    problem_id = table["attrs"].get("data-problem", "")
    unit = table["attrs"].get("data-unit", "")
    problem = (document.get("problems") or {}).get(problem_id) or {}
    group = next((item for item in problem.get("other_units") or [] if item.get("unit") == unit), None)
    if group is None:
        return [f"{label} {problem_id} ranks {unit!r} and the board has no such unit table"]
    return _check_rows(f"{label} {problem_id} {unit}", table, list(group.get("rows") or []), unit_per_image(group))


def _check_budget(label: str, table: dict, document: dict) -> list[str]:
    problem_id = table["attrs"].get("data-problem", "")
    problem = (document.get("problems") or {}).get(problem_id) or {}
    rows = list(problem.get("over_budget") or [])
    return _check_rows(f"{label} {problem_id} budget", table, rows, budget_per_image(problem))


def _check_headline(label: str, table: dict, document: dict) -> list[str]:
    problem_id = table["attrs"].get("data-problem", "")
    problem = (document.get("problems") or {}).get(problem_id)
    ranked = list(problem.get("ranked") or []) if problem else []
    body = _ranked_body(table)
    if not ranked:
        if body:
            return [f"{label} {problem_id} headline has a row and the board has no full run"]
        return []
    if len(body) != 1:
        return [f"{label} {problem_id} headline rows {len(body)} != 1"]
    per_image = _show_per_image(problem) if problem else False
    got = _cell_map(body[0])
    best = headline_row(ranked)
    expected = dict(ranked_cells(best, per_image)) if best is not None else {}
    errors = []
    for field, value in expected.items():
        if got.get(field) != value:
            errors.append(f"{label} {problem_id} headline {field} is {got.get(field)!r}, board has {value!r}")
    return errors


def _page_texts(root: Path) -> list[tuple[str, str]]:
    pages: list[Path] = []
    include = root / "docs" / "include"
    for name in ("sota.org", "v2-board.org", "collection.org", "codes.org"):
        pages.append(include / name)
    generated = root / "docs" / "orgmode" / "generated"
    for folder in ("suites", "codes"):
        directory = generated / folder
        if directory.is_dir():
            pages.extend(sorted(directory.rglob("*.org")))
    org = root / "docs" / "orgmode"
    for name in ("index.org", "codes.org", "archive.org", "board.org", "run.org"):
        pages.append(org / name)
    build = root / "docs" / "build"
    if build.is_dir():
        pages.extend(sorted(build.rglob("*.html")))
    found: list[tuple[str, str]] = []
    for path in pages:
        if path.is_file():
            found.append((str(path.relative_to(root)), path.read_text(encoding="utf-8")))
    return found


def _require(text: str, needle: str, label: str, errors: list[str]) -> None:
    if needle not in text:
        errors.append(f"{label} is missing {needle}")


def _headline_ids(text: str) -> set[str]:
    found: set[str] = set()
    for table in _parse_tables(text):
        if table["attrs"].get("data-board-table") != "headline":
            continue
        problem_id = table["attrs"].get("data-problem", "")
        if problem_id:
            found.add(problem_id)
    return found


def check_site(root: Path, document: dict | None = None) -> list[str]:
    """Compare rendered v2 tables with a fresh board.

    ``docs/build`` is included when that directory exists.
    A board already built for ``root`` is reused when it is given.
    """
    root = Path(root)
    if document is None:
        try:
            document = build_board(root)
        except MissingAsvCommit as exc:
            return [str(exc)]
    from .check import tuned_row_errors

    problems = load_all(root / "problems") if (root / "problems").is_dir() else {}
    registry = _registry(root)
    errors: list[str] = tuned_row_errors(document)
    pages = _page_texts(root)
    if not pages:
        errors.append("site pages are missing")
        return errors
    texts = {label: text for label, text in pages}
    seen_code: set[tuple[str, str, str]] = set()
    for label, text in pages:
        for caption in STALE_CAPTIONS:
            if caption in text:
                errors.append(f"{label} still has the old caption {caption!r}")
        for table in _parse_tables(text):
            kind = table["attrs"].get("data-board-table", "")
            if kind == "ranked":
                errors.extend(_check_ranked(label, table, document))
            elif kind == "headline":
                errors.extend(_check_headline(label, table, document))
            elif kind == "family":
                errors.extend(_check_family(label, table, document))
            elif kind == "unit":
                errors.extend(_check_unit(label, table, document))
            elif kind == "budget":
                errors.extend(_check_budget(label, table, document))
            elif kind == "code-rows":
                errors.extend(_check_code_rows(label, table, document))
                for row in table["rows"]:
                    problem_id = row["attrs"].get("data-problem", "")
                    shown = row["attrs"].get("data-label", "")
                    if problem_id and shown:
                        seen_code.add((problem_id, shown, _cell_map(row).get("tuning", "")))

    for problem in problems.values():
        suite_label = f"docs/orgmode/generated/suites/{problem['suite']}/{problem['problem']}.org"
        suite = texts.get(suite_label, "")
        if not suite:
            errors.append(f"{suite_label} is missing")
            continue
        _require(
            suite,
            f'data-board-table="ranked" data-problem="{problem["id"]}"',
            suite_label,
            errors,
        )
        board_problem = (document.get("problems") or {}).get(problem["id"]) or {}
        slug = str(problem["id"]).replace("/", "-")
        from .site_pages import profile_worth_showing

        if profile_worth_showing(board_problem):
            _require(suite, f"{slug}-profile.svg", suite_label, errors)
        harness = [
            row
            for row in board_problem.get("ranked") or []
            if row.get("par2_mean") is not None and row.get("success_rate") is not None
        ]
        if harness:
            _require(suite, f"{slug}-cost.svg", suite_label, errors)
        families = {str(row.get("family") or "") for row in board_problem.get("ranked") or []}
        for family in families:
            _require(
                suite,
                f'data-board-table="family" data-family="{family}" data-problem="{problem["id"]}"',
                suite_label,
                errors,
            )
        unscored = [row for row in board_rows(board_problem) if row.get("failure_note")]
        if unscored:
            _require(suite, 'data-board-note="failures"', suite_label, errors)
        for row in unscored:
            _require(suite, html.escape(f"{row.get('label')} ({row['failure_note']})"), suite_label, errors)
        differs = difference_rows(board_problem)
        if differs:
            _require(suite, 'data-board-note="differences"', suite_label, errors)
        for row in differs:
            _require(suite, html.escape(difference_text(row)), suite_label, errors)
        if inferred_rows(board_problem):
            _require(suite, 'data-board-note="inferred"', suite_label, errors)
        if board_problem.get("over_budget"):
            _require(suite, f'data-board-table="budget" data-problem="{problem["id"]}"', suite_label, errors)
        for group in board_problem.get("other_units") or []:
            _require(
                suite,
                f'data-board-table="unit" data-unit="{html.escape(str(group.get("unit") or ""))}" '
                f'data-problem="{problem["id"]}"',
                suite_label,
                errors,
            )
        for name in ("docs/include/sota.org", "docs/include/collection.org"):
            page = texts.get(name, "")
            if not page:
                errors.append(f"{name} is missing")
                continue
            _require(
                page,
                f'data-board-table="headline" data-problem="{problem["id"]}"',
                name,
                errors,
            )

    board_include = "docs/include/v2-board.org"
    board_text = texts.get(board_include, "")
    if not board_text:
        errors.append(f"{board_include} is missing")
    else:
        found = _headline_ids(board_text)
        for problem_id in (document.get("problems") or {}):
            if problem_id not in found:
                errors.append(f"{board_include} headline is missing {problem_id}")

    from .families import tuning_text

    for problem_id, problem in (document.get("problems") or {}).items():
        for row in board_rows(problem):
            key = (problem_id, str(row.get("label") or ""), tuning_text(row))
            if key not in seen_code:
                shown = key[1] if key[2] in ("", "—") else f"{key[1]} tuning {key[2]}"
                errors.append(f"code page is missing {problem_id} {shown}")
            name = _code_name(row, registry)
            slug = "".join(ch.lower() if ch.isalnum() else "-" for ch in name).strip("-")
            page = texts.get(f"docs/orgmode/generated/codes/{slug}.org", "")
            if not page:
                errors.append(f"docs/orgmode/generated/codes/{slug}.org is missing")
            else:
                label = str(row.get("label") or "")
                if label not in page and html.escape(label) not in page:
                    errors.append(f"docs/orgmode/generated/codes/{slug}.org is missing {label}")

    build = root / "docs" / "build"
    if build.is_dir():
        index = texts.get("docs/build/index.html", "")
        if not index:
            errors.append("docs/build/index.html is missing")
        elif 'data-bench="suites"' not in index and 'data-board-table="headline"' not in index:
            errors.append("docs/build/index.html has no suite table")
        built_board = "docs/build/board.html"
        board_html = texts.get(built_board, "")
        if not board_html:
            errors.append(f"{built_board} is missing")
        else:
            found = _headline_ids(board_html)
            for problem_id in (document.get("problems") or {}):
                if problem_id not in found:
                    errors.append(f"{built_board} headline is missing {problem_id}")
        for problem in problems.values():
            built = f"docs/build/generated/suites/{problem['suite']}/{problem['problem']}.html"
            page = texts.get(built, "")
            if not page:
                errors.append(f"{built} is missing")
                continue
            _require(
                page,
                f'data-board-table="ranked" data-problem="{problem["id"]}"',
                built,
                errors,
            )
    errors.extend(ledger_summary_errors(root))
    return errors


def ledger_summary_errors(root: Path) -> list[str]:
    """Derived catalog totals have to match the search ledgers.

    A ``par2_mean`` on a develop saddle dat is the PAR-2 of that dat's
    ``.starts.jsonl``. ``force_calls`` is the sum of those searches plus the
    ``minimize_calls`` named in the dat comment. ``metrics.mean`` in the
    companion ``.v2.json`` is that same PAR-2.
    """
    import json
    import math
    import re

    from .dat import DatError, parse_lenient
    from .score import score_v2

    errors: list[str] = []
    campaign = Path(root) / "results" / "campaign"
    if not campaign.is_dir():
        return errors
    names = list(campaign.glob("rgsaddle-develop-*.dat"))
    names += list(campaign.glob("eon-3.5.0-saddle-*.dat"))
    names += list(campaign.glob("eon-3.5.0-d9cc6c5be-*.dat"))
    for dat in sorted(names):
        starts = dat.with_suffix(".starts.jsonl")
        if not starts.is_file():
            continue
        try:
            text = dat.read_text(encoding="utf-8")
            fields, _duplicates = parse_lenient(text)
        except (OSError, DatError) as exc:
            errors.append(f"{dat.name} cannot be read: {exc}")
            continue
        records = []
        for line in starts.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            try:
                records.append(json.loads(line))
            except json.JSONDecodeError as exc:
                errors.append(f"{dat.name} ledger line is not json: {exc}")
                records = []
                break
        if not records or "force_calls" not in records[0]:
            continue
        total = sum(float(row["force_calls"]) for row in records)
        comment = text.splitlines()[0] if text else ""
        extra_match = re.search(r"minimize_calls (\d+)", comment)
        extra = int(extra_match.group(1)) if extra_match else 0
        stated = fields.get("force_calls")
        if stated in (None, ""):
            comment_calls = re.search(r"force_calls (\d+)", comment)
            stated = comment_calls.group(1) if comment_calls else ""
        if stated not in (None, ""):
            if not math.isclose(float(stated), total + extra, rel_tol=0.0, abs_tol=0.1):
                errors.append(f"{dat.name} force_calls {stated} is not the ledger sum {total + extra:g}")
        if not fields.get("par2_mean"):
            continue
        cap = int(float(fields["cap"])) if fields.get("cap") else None
        try:
            scored = score_v2(
                [
                    {
                        "force_calls": float(row["force_calls"]),
                        "success": bool(row.get("success")),
                        "failure": row.get("failure"),
                        "reasons": row.get("reasons") or [],
                    }
                    for row in records
                ],
                cap,
            )
        except (TypeError, ValueError, RuntimeError) as exc:
            errors.append(f"{dat.name} ledger cannot be scored: {exc}")
            continue
        got = scored.get("par2_mean")
        if got is None or not math.isclose(float(fields["par2_mean"]), float(got), rel_tol=1e-9, abs_tol=1e-4):
            errors.append(f"{dat.name} par2_mean {fields['par2_mean']} is not the ledger PAR-2 {got}")
        v2_path = dat.with_suffix(".v2.json")
        if not v2_path.is_file() or got is None:
            continue
        document = json.loads(v2_path.read_text(encoding="utf-8"))
        runs = document.get("runs") or []
        if not runs:
            continue
        mean = (runs[0].get("metrics") or {}).get("mean")
        if mean is None or not math.isclose(float(mean), float(got), rel_tol=1e-9, abs_tol=1e-4):
            errors.append(f"{v2_path.name} metrics.mean {mean} is not the ledger PAR-2 {got}")
    return errors
