"""Method families for a ranked row.

A ranked row is keyed by code, version, and method or preset. The family
is derived from that method. ``docs/design/families.md`` is the map.
"""

from __future__ import annotations

import re

FAMILIES: tuple[tuple[str, str], ...] = (
    ("band", "Band / NEB"),
    ("min-mode", "Minimum mode"),
    ("single-ended", "Single-ended saddle"),
    ("connect", "Connect / double-ended"),
    ("global", "Basin hopping / global"),
    ("minimize", "Minimizers"),
)

FAMILY_TITLE = dict(FAMILIES)

# Cartesian coordinates for the finite-difference Hessian equivalent.
# One forward difference calls the force once per coordinate.
COORDINATES: dict[str, int] = {
    "minimization/lj38": 114,
    "minimization/lj38-noise": 114,
    "tsopt/LJ38": 114,
    "lowest-eigenvector/lj38": 114,
    "double-ended-saddle-search/lj38": 114,
    "double-ended-saddle-search/lj38_2ts_separation": 114,
    "globalopt/lj38": 114,
    "globalopt/lj75": 225,
    "globalopt/lj98": 294,
    "globalopt/lj100-binary": 300,
    "globalopt/lj150": 450,
    "saddle-search/pt-island": 1029,
    "tsopt/pt-island": 1029,
    "double-ended-saddle-search/pt-island": 1029,
    "neb/Pt-heptamer": 1029,
    "hTST/Pt": 1029,
    "accelerated-md/aladatom": 303,
    "accelerated-md/standard_aladatom": 303,
    "hTST/Al": 303,
}

# ``tuned`` is the rejected spelling and stays off the ranked table.
# ``adjusted`` is a settings class. Those rows rank, and the table
# shows the tuning value. The set is still the pair the older gate used.
ADJUSTED_TOKENS = frozenset({"tuned", "adjusted"})
SHORT_TOKENS = frozenset({"partial", "short"})


def family_title(family_id: str) -> str:
    return FAMILY_TITLE.get(family_id, family_id)


def coordinate_count(problem: dict | None) -> int | None:
    """Coordinates in one finite-difference Hessian, when the problem states them."""
    if not problem:
        return None
    stated = problem.get("coordinates")
    if isinstance(stated, int) and stated > 0:
        return stated
    mobile = problem.get("mobile_atoms")
    atoms = problem.get("atoms")
    if mobile not in (None, ""):
        return 3 * int(mobile)
    if atoms not in (None, ""):
        return 3 * int(atoms)
    return COORDINATES.get(str(problem.get("id") or ""))


def finite_difference_calls(hessian_calls: float | None, coordinates: int | None) -> float | None:
    """Force calls for one forward difference per coordinate.

    No problem file states another multiplier. One analytic Hessian stands
    for ``coordinates`` force calls, which is 3N for a full Cartesian Hessian.
    """
    if hessian_calls is None:
        return None
    if hessian_calls == 0:
        return 0.0
    if coordinates is None:
        return None
    return float(hessian_calls) * int(coordinates)


def version_text(code_version: str, commit: str = "") -> str:
    text = str(code_version or "").strip()
    if len(text) >= 2 and text[0] == "(" and text[-1] == ")":
        text = text[1:-1].strip()
    if text:
        return text
    commit = str(commit or "").strip()
    if not commit:
        return ""
    if commit.startswith("r") and commit[1:].isdigit():
        return commit
    return commit[:12]


def display_code(code: str, registry: list[dict] | None = None) -> str:
    text = str(code or "").strip()
    if not text or not registry:
        return text
    key = text.lower()
    for pin in registry:
        names = {str(pin.get("id") or "").lower(), str(pin.get("name") or "").lower()}
        names.discard("")
        if key in names and pin.get("name"):
            return str(pin["name"])
    return text


def _plain_name(value: object) -> str:
    """A stock method name. A parameter record is not a method."""
    if isinstance(value, dict):
        return ""
    text = str(value or "").strip()
    if not text or text[0] in "{[":
        return ""
    return text


def method_name(template: dict | None, fields: dict | None = None, algorithm: str = "") -> str:
    """Stock method or preset. An explicit method or preset wins over the optimizer name."""
    template = template or {}
    fields = fields or {}
    for source in (fields, template):
        preset = _plain_name(source.get("preset"))
        if preset:
            return preset
        method = _plain_name(source.get("method"))
        if method:
            return method
    named = _plain_name(fields.get("algorithm") or template.get("algorithm") or algorithm)
    if named:
        return named
    return str(template.get("id") or fields.get("template") or "").strip()


def row_label(code: str, version: str, method: str) -> str:
    """``eOn (develop 500350d9) · Lanczos improved``."""
    code = str(code or "").strip()
    version = str(version or "").strip()
    method = str(method or "").strip()
    if code and version and method:
        return f"{code} ({version}) · {method}"
    if code and method:
        return f"{code} · {method}"
    if code and version:
        return f"{code} ({version})"
    return code or method or version


def family_of(method: str, *, suite: str = "", kind: str = "") -> str:
    """Pick one family from the method string, then the problem suite."""
    text = str(method or "").lower()
    kind_text = str(kind or "").lower()
    suite_text = str(suite or "")
    if any(token in text for token in ("hybrid eigenvector", "dijkstra", "connect")):
        return "connect"
    if any(token in text for token in ("neb", "nudged", "elastic band")):
        return "band"
    if "band and dimer" in text and suite_text in {"neb", "double-ended-saddle-search"}:
        return "connect"
    if kind_text in {"de-2ts-mode", "min-mode", "mode"} or any(
        token in text for token in ("dimer", "lanczos", "lowest eigenvector", "min-mode", "minimum mode", "ssdimer")
    ):
        return "min-mode"
    if "sella" in text and suite_text == "minimization":
        return "minimize"
    if any(token in text for token in ("p-rfo", "prfo", " rfo", "artn", "eigenvector following", "sella", "softsaddle")):
        return "single-ended"
    if any(
        token in text
        for token in ("basin", "hopping", "paving", "bhpt", "airss", "minima hopping", "symmetris", "monte carlo")
    ):
        return "global"
    if suite_text == "globalopt":
        return "global"
    if suite_text == "lowest-eigenvector":
        return "min-mode"
    if suite_text in {"tsopt", "saddle-search"}:
        return "single-ended"
    if suite_text in {"neb", "double-ended-saddle-search"}:
        return "connect"
    return "minimize"


def is_adjusted(row: dict) -> bool:
    """True when the recorded settings differ from the stock method.

    The row stays out of the stock-method collapse so that configuration
    remains visible. An ``adjusted`` row then ranks. A ``tuned`` row is
    withheld on its own.
    """
    tuning = str(row.get("tuning") or row.get("profile") or "").strip().lower()
    if tuning in ADJUSTED_TOKENS:
        return True
    template = str(row.get("template") or "")
    return template.endswith("-tuned") or template.endswith("-adjusted")


_ASSIGNMENT = re.compile(
    r"[A-Za-z][A-Za-z0-9_]*\s*=\s*(?:'[^']*'|\"[^\"]*\"|[^\s,;]+)"
)
_ENTRY_MEMORY = re.compile(r"(?:^|[-_])M(\d+)(?=[-_]|$)")
_ENTRY_MAXSTEP = re.compile(r"maxstep([0-9]*\.?[0-9]+)", re.IGNORECASE)
_IMAGE_WORDS = {
    "one": "1",
    "two": "2",
    "three": "3",
    "four": "4",
    "five": "5",
    "six": "6",
    "seven": "7",
    "eight": "8",
}


def stated_assignments(text: str) -> str:
    """Parameter assignments written on an algorithm or method line.

    The returned text is the line's own slice, so a comma the line wrote
    stays in the tuning cell.
    """
    raw = str(text or "")
    matches = list(_ASSIGNMENT.finditer(raw))
    if not matches:
        return ""
    return raw[matches[0].start() : matches[-1].end()].strip()


def settings_from_entry(entry: str) -> str:
    """Memory and max step encoded in an archived entry name."""
    parts = []
    memory = _ENTRY_MEMORY.search(str(entry or ""))
    step = _ENTRY_MAXSTEP.search(str(entry or ""))
    if memory:
        parts.append(f"M={memory.group(1)}")
    if step:
        parts.append(f"maxstep={step.group(1)}")
    return " ".join(parts)


def settings_from_comments(text: str) -> str:
    """Words or numbers a comment states were used.

    Numeric settings come first. When none match, the cell is the
    finite-difference expansion the comment states, first order or
    second order, including the parenthetical the comment wrote.
    """
    flat = " ".join(str(text or "").split())
    if not flat:
        return ""
    parts: list[str] = []
    memory = re.search(r"memory length was set to (\d+)", flat, re.IGNORECASE)
    move = re.search(r"maximum move distance was ([0-9]+(?:\.[0-9]+)?)", flat, re.IGNORECASE)
    if move is None:
        move = re.search(r"max move of ([0-9]+(?:\.[0-9]+)?)", flat, re.IGNORECASE)
    hess = re.search(
        r"initial diagonal inverse hessian equal to ([0-9]+(?:\.[0-9]+)?) distance squared per energy",
        flat,
        re.IGNORECASE,
    )
    alpha = re.search(r"\\alpha = ([0-9]+(?:\.[0-9]+)?)", flat)
    alpha0 = re.search(r"\\alpha_0\$ was set to ([0-9]+(?:\.[0-9]+)?)", flat)
    images = re.search(
        r"\b(one|two|three|four|five|six|seven|eight|\d+) images are used\b",
        flat,
        re.IGNORECASE,
    )
    if memory:
        parts.append(f"memory {memory.group(1)}")
    if move:
        parts.append(f"max move {move.group(1)}")
    if hess:
        parts.append(
            f"initial diagonal inverse hessian {hess.group(1)} distance squared per energy"
        )
    if alpha:
        parts.append(f"alpha={alpha.group(1)}")
    if alpha0:
        parts.append(f"alpha_0={alpha0.group(1)}")
    if images:
        token = images.group(1)
        parts.append(f"{_IMAGE_WORDS.get(token.casefold(), token)} images")
    if parts:
        return ", ".join(parts)
    order = re.search(
        r"\b((?:first|second) order\s*\([^)]+\))",
        flat,
        re.IGNORECASE,
    )
    if order:
        return order.group(1)
    return ""


def tuning_from_note(note: str) -> str:
    """Settings a template note states in its own words.

    A note that opens with Default records that class. A note that says
    published settings records that class. A note that states a memory
    value as the change, the scored setting, or the matching setting
    records that memory.
    """
    text = " ".join(str(note or "").split())
    lowered = text.casefold()
    if not lowered:
        return ""
    if lowered.startswith("default"):
        return "default"
    if "published settings" in lowered:
        return "published settings"
    for pattern in (
        r"\bmemory\s+(\d+)\s+is the only change\b",
        r"\bmemory\s+(\d+)\s+is the setting\b",
        r"\bmemory\s+(\d+)\s+matches\b",
    ):
        memory = re.search(pattern, lowered)
        if memory:
            return f"memory {memory.group(1)}"
    return ""


def tuning_text(row: dict) -> str:
    """Settings text shown on the board and the problem pages."""
    text = str(row.get("tuning") or row.get("profile") or "").strip()
    if text:
        return text
    template = str(row.get("template") or "")
    if template.endswith("-tuned"):
        return "tuned"
    if template.endswith("-adjusted"):
        return "adjusted"
    return "—"


def is_short_token(value: str) -> bool:
    return str(value or "").strip().lower() in SHORT_TOKENS
