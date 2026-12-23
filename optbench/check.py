"""Check archived benchmark.dat rows against problem contracts."""

from __future__ import annotations

import json
import os
import re
import tomllib
from pathlib import Path

from .corrections import correction_errors
from .counts import count_errors
from .dat import normalize
from .differences import difference_errors
from .problems import load_all
from .units import unit_errors

# Public text, published board files, and path tokens. Schema fields inside
# campaign records stay as written.
_BANNED_PHRASES = (
    "not rerun",
    "not run",
    "paper row",
    "paper baseline",
    "10% band",
    "wilson interval",
    "inside band",
    "outside band",
)
_BANNED_TOKENS = {"smoke", "legacy", "current", "comparable", "partial"}
_TEXT_SUFFIXES = {".md", ".org", ".rst", ".css", ".yml", ".yaml", ".html"}
_SKIP_DIRS = {".git", ".venv", ".asv", "env", "__pycache__", "build", "doctrees", ".pixi", "node_modules"}


def _banned_hits(text: str) -> list[str]:
    lower = text.lower()
    hits: list[str] = []
    seen: set[str] = set()
    for phrase in _BANNED_PHRASES:
        if phrase in lower and phrase not in seen:
            hits.append(phrase)
            seen.add(phrase)
    for token in re.findall(r"[a-z0-9]+", lower):
        if token.startswith("repro") or token in _BANNED_TOKENS:
            if token not in seen:
                hits.append(token)
                seen.add(token)
    return hits


def _banned_text_files(root: Path) -> list[Path]:
    found: list[Path] = []
    entry = root / "softsaddle" / "entry.toml"
    if entry.is_file():
        found.append(entry)
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [name for name in dirnames if name not in _SKIP_DIRS]
        for name in filenames:
            path = Path(dirpath) / name
            suffix = path.suffix.lower()
            relative = path.relative_to(root)
            if suffix in _TEXT_SUFFIXES:
                found.append(path)
            elif suffix == ".json" and relative.parts[:2] == ("results", "board"):
                found.append(path)
    return found


def banned_word_errors(root: Path) -> list[str]:
    """Reject banned words in site text, docs, board files, and path tokens."""
    errors: list[str] = []
    root = Path(root)
    for path in _banned_text_files(root):
        try:
            text = path.read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            continue
        hits = _banned_hits(text)
        if hits:
            errors.append(f"{path.relative_to(root)} contains {', '.join(hits)}")
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [name for name in dirnames if name not in _SKIP_DIRS]
        relative_dir = Path(dirpath).relative_to(root)
        names = list(dirnames) + filenames
        for name in names:
            relative = (relative_dir / name).as_posix()
            if relative == ".":
                continue
            hits = _banned_hits(relative)
            if hits:
                errors.append(f"{relative} path contains {', '.join(hits)}")
    return errors


def load_oracle(path: Path) -> list[dict]:
    rows = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        row = json.loads(line)
        row["_line"] = lineno
        rows.append(row)
    return rows


def missing_keys(problem: dict, fields: dict[str, str]) -> list[str]:
    canonical, _renamed = normalize(fields)
    required = problem["metrics"]["required"]
    return [key for key in required if key not in canonical]


def archive_gaps(problems: dict[str, dict], rows: list[dict]) -> list[str]:
    """Ways an archived file departs from its problem contract."""
    gaps: list[str] = []
    for row in rows:
        ident = f"{row['suite']}/{row['problem']}"
        problem = problems.get(ident)
        if problem is None:
            continue
        _canonical, renamed = normalize(row["fields"])
        for old, new in renamed:
            gaps.append(f"spelling {row['path']} {old} -> {new}")
        if problem.get("contract") == "stated":
            for key in missing_keys(problem, row["fields"]):
                gaps.append(f"missing {row['path']} {key}")
        for item in row.get("duplicates") or []:
            gaps.append(
                f"duplicate {row['path']} {item['key']} kept {item['kept']!r} also {item['also']!r}"
            )
    return gaps


_HELD_BACK_FILES = ("optbench/board.py", "optbench/findings.py")
_HELD_BACK_MARKERS = (
    "def " + "holdback(",
    "def " + "_apply_omitted(",
    "def " + "_matches_hold(",
    "class " + "Hold:",
    '"hold":',
    "'hold':",
)


def held_back_errors(root: Path) -> list[str]:
    """Reject a list that keeps templates off the ranked table."""
    errors: list[str] = []
    for rel in _HELD_BACK_FILES:
        path = root / rel
        if not path.is_file():
            continue
        text = path.read_text(encoding="utf-8")
        if any(marker in text for marker in _HELD_BACK_MARKERS):
            errors.append(f"{rel} keeps templates off the ranked table")
    ledger = root / "oracle" / "findings.jsonl"
    if ledger.is_file():
        for lineno, line in enumerate(ledger.read_text(encoding="utf-8").splitlines(), 1):
            if not line.strip():
                continue
            row = json.loads(line)
            beside = row.get("beside") or {}
            if (isinstance(beside, dict) and ("omitted" in beside or "hold" in beside)) or "hold" in row:
                errors.append(
                    f"oracle/findings.jsonl line {lineno} keeps templates off the ranked table"
                )
                break
    return errors


def _sets_tuned_true(value: object) -> bool:
    """True when a template document sets the boolean ``tuned`` key."""
    if isinstance(value, dict):
        if value.get("tuned") is True:
            return True
        return any(_sets_tuned_true(item) for item in value.values())
    if isinstance(value, list):
        return any(_sets_tuned_true(item) for item in value)
    return False


def _sets_tuning_tuned(value: object) -> bool:
    """True when a template document sets ``tuning = "tuned"``."""
    if isinstance(value, dict):
        if value.get("tuning") == "tuned":
            return True
        return any(_sets_tuning_tuned(item) for item in value.values())
    if isinstance(value, list):
        return any(_sets_tuning_tuned(item) for item in value)
    return False


def tuned_template_errors(root: Path) -> list[str]:
    """Templates named ``*-tuned``, setting ``tuned = true``, or ``tuning = "tuned"``.

    The name is the file stem or the template id. The label is rejected on
    every id, not only on a ranked row.
    """
    directory = Path(root) / "templates"
    if not directory.is_dir():
        return []
    errors: list[str] = []
    for path in sorted(directory.rglob("*.toml")):
        rel = path.relative_to(root)
        try:
            data = tomllib.loads(path.read_text(encoding="utf-8"))
        except tomllib.TOMLDecodeError as exc:
            if path.stem.endswith("-tuned"):
                errors.append(f"tuned template {rel} unreadable {exc}")
            continue
        ident = str(data.get("id") or "")
        if (
            path.stem.endswith("-tuned")
            or ident.endswith("-tuned")
            or _sets_tuned_true(data)
            or _sets_tuning_tuned(data)
        ):
            errors.append(f"tuned template {rel}")
    return errors


# Stored string ``node`` and ``host`` values, and ``machine`` under
# ``results/asv``, may use only these labels.
# ``unspecified`` and ``localhost`` are neutral.
# ``xeon-8c`` is the committed Xeon archive label.
# ``workstation-a`` is the campaign label.
_NEUTRAL_HOST_LABELS = frozenset({"unspecified", "localhost"})
_HOST_LABEL_ALLOWLIST = frozenset({"xeon-8c", "workstation-a"})
_ALLOWED_HOST_LABELS = _NEUTRAL_HOST_LABELS | _HOST_LABEL_ALLOWLIST
_LABEL_KEYS = frozenset({"node", "host"})
_ASV_LABEL_KEYS = _LABEL_KEYS | {"machine"}


def _stored_label_errors(document: object, rel: str, errors: list[str], keys: frozenset[str] = _LABEL_KEYS) -> None:
    if isinstance(document, dict):
        for key, value in document.items():
            if key in keys and isinstance(value, str):
                if value not in _ALLOWED_HOST_LABELS:
                    errors.append(f"{rel} {key} is {value!r}")
            else:
                _stored_label_errors(value, rel, errors, keys)
    elif isinstance(document, list):
        for item in document:
            _stored_label_errors(item, rel, errors, keys)


def stored_host_label_errors(root: Path) -> list[str]:
    """``node`` and ``host`` in stored results are neutral or allowlisted.

    JSON and JSONL records are walked.
    A ``.dat`` line ``host <label>`` or ``node <label>`` is the same
    field.
    Under ``results/asv`` the label is also read from ``machine``.
    That covers ``params.machine`` in a result and ``machine`` in
    ``machine.json``.
    Elsewhere provenance stores an architecture such as ``x86_64``
    under ``machine``, so ``machine`` is not read there.
    """
    results = Path(root) / "results"
    if not results.is_dir():
        return []
    errors: list[str] = []
    for path in sorted(results.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(root).as_posix()
        if path.suffix == ".json":
            try:
                document = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, UnicodeError, json.JSONDecodeError) as exc:
                errors.append(f"{rel} is unreadable {exc}")
                continue
            keys = _ASV_LABEL_KEYS if rel.startswith("results/asv/") else _LABEL_KEYS
            _stored_label_errors(document, rel, errors, keys)
        elif path.suffix == ".jsonl":
            try:
                lines = path.read_text(encoding="utf-8").splitlines()
            except (OSError, UnicodeError) as exc:
                errors.append(f"{rel} is unreadable {exc}")
                continue
            for lineno, line in enumerate(lines, 1):
                if not line.strip():
                    continue
                try:
                    document = json.loads(line)
                except json.JSONDecodeError as exc:
                    errors.append(f"{rel}:{lineno} is unreadable {exc}")
                    continue
                _stored_label_errors(document, f"{rel}:{lineno}", errors)
        elif path.suffix == ".dat":
            try:
                lines = path.read_text(encoding="utf-8").splitlines()
            except (OSError, UnicodeError) as exc:
                errors.append(f"{rel} is unreadable {exc}")
                continue
            for lineno, line in enumerate(lines, 1):
                parts = line.split(None, 1)
                if len(parts) == 2 and parts[0] in _LABEL_KEYS and parts[1] not in _ALLOWED_HOST_LABELS:
                    errors.append(f"{rel}:{lineno} {parts[0]} is {parts[1]!r}")
    return errors


def tuned_row_errors(document: dict) -> list[str]:
    """Board rows whose template is tuned, on every list."""
    errors: list[str] = []

    def one(row: object, where: str) -> None:
        if not isinstance(row, dict):
            return
        template = str(row.get("template") or "")
        if template.endswith("-tuned") or row.get("tuned") is True or row.get("tuning") == "tuned":
            errors.append(f"tuned row {where} {template or where}")

    for problem_id, problem in (document.get("problems") or {}).items():
        if not isinstance(problem, dict):
            continue
        for bucket in ("ranked", "partial", "history", "not_comparable"):
            for row in problem.get(bucket) or []:
                one(row, f"{problem_id} {bucket}")
    for bucket in ("partial", "history", "not_comparable", "unparsed", "unmapped"):
        for row in document.get(bucket) or []:
            one(row, bucket)
    return errors


def check(problems_dir: Path, oracle_path: Path) -> int:
    """Return 0 when archive gaps match oracle/archive_gaps.txt."""
    problems = load_all(problems_dir)
    rows = load_oracle(oracle_path)
    counts: dict[str, int] = {}
    root = oracle_path.resolve().parent.parent
    from .site import _primary

    structural: list[str] = (
        correction_errors(root, rows)
        + difference_errors(root, rows)
        + count_errors(root, rows)
        + unit_errors(problems, _primary)
    )
    for row in rows:
        ident = f"{row['suite']}/{row['problem']}"
        counts[ident] = counts.get(ident, 0) + 1
        problem = problems.get(ident)
        if problem is None:
            structural.append(f"{ident} has an oracle row and no problem file")
            continue
        if problem.get("contract") in {"partial", "shared"}:
            missing = missing_keys(problem, row["fields"])
            for key in missing:
                structural.append(f"contract {row['path']} missing {key}")
    for ident, problem in problems.items():
        expected = problem.get("entry_count")
        got = counts.get(ident, 0)
        if expected is not None and expected != got:
            structural.append(f"{ident} entry_count is {expected}, oracle has {got}")
    gaps = archive_gaps(problems, rows)
    known_path = oracle_path.parent / "archive_gaps.txt"
    known = known_path.read_text(encoding="utf-8").splitlines() if known_path.exists() else []
    print(f"entries {len(rows)}")
    print(f"problems {len(problems)}")
    print(f"archive_gaps {len(gaps)}")
    if structural:
        print(f"structural {len(structural)}")
        for line in structural:
            print(line)
        return 1
    if gaps != known:
        print("archive gaps do not match oracle/archive_gaps.txt")
        for line in gaps:
            if line not in known:
                print(f"+ {line}")
        for line in known:
            if line not in gaps:
                print(f"- {line}")
        return 1
    tuned = tuned_template_errors(root)
    if tuned:
        print(f"tuned {len(tuned)}")
        for line in tuned:
            print(line)
        return 1
    from .board import build_board, rank_violations
    from .campaign import list_templates
    from .pins import pin_errors
    from .site_check import check_site

    site_errors = check_site(root)
    document = build_board(root)
    site_errors.extend(rank_violations(document))
    site_errors.extend(pin_errors(root, list_templates(root), document["_scored_rows"]))
    site_errors.extend(held_back_errors(root))
    site_errors.extend(banned_word_errors(root))
    site_errors.extend(stored_host_label_errors(root))
    if site_errors:
        print(f"site {len(site_errors)}")
        for line in site_errors:
            print(line)
        return 1
    print("site tables match the board")
    from .findings import findings_errors

    finding_errors = findings_errors(root)
    if finding_errors:
        print(f"findings {len(finding_errors)}")
        for line in finding_errors:
            print(line)
        return 1
    print("findings match the archive rows")
    return 0
