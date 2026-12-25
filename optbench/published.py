"""Published molecular results as archived board rows.

``archive/published`` holds the per-run records that the source
repositories publish for the molecular problems. ``build`` reduces them
to one ``benchmark.dat`` per code, version, and method, and writes the
ledger ``oracle/published.jsonl``. The board reads that ledger beside
``oracle/entries.jsonl``. The 2014 oracle stays as it is.

Each row keeps the source flag for success. A small-molecule start
whose recorded saddle force is above the problem stop is a failure
even when that flag is set. The mean, median, minimum and maximum
cover the successful runs only. A failed run is counted in ``nfailed``
and the board charges it twice its cap.
"""

from __future__ import annotations

import csv
import hashlib
import json
import statistics
import sys
import tomllib
from collections import defaultdict
from pathlib import Path

from .score import half_even

LEDGER = Path("oracle") / "published.jsonl"
PUBLISHED = Path("archive") / "published"

GPR_SELLA = "https://github.com/TheochemUI/gpr_sella_repro"
GPR_SELLA_REV = "fbd28432ab5a641d9a13055d94131fa66039460c"
GPRIDGE_RUNS = "https://github.com/HaoZeke/gpridge_repro"
GPRIDGE_RUNS_REV = "ad309336fa4d007c63ff7c448e6921d1857c64ab"
ANNEAL = "https://github.com/HaoZeke/anneal"
ANNEAL_REV = "cb0cfbfa0cfae21b62cc32037defc5327dc52a51"

MORSE_SYSTEMS = (
    "m30r6",
    "m30r14",
    "m35r6",
    "m37r6",
    "m38r6",
    "m38r14",
    "m43r6",
    "m44r6",
    "m55r6",
    "m55r14",
    "m60r6",
    "m70r3",
    "m70r6",
    "m70r10",
    "m70r14",
    "m80r3",
    "m80r6",
    "m80r10",
    "m80r14",
)


def load_published(root: Path) -> list[dict]:
    """Rows of ``oracle/published.jsonl``, or an empty list."""
    path = Path(root) / LEDGER
    if not path.is_file():
        return []
    rows = []
    for lineno, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        row = json.loads(line)
        row["_line"] = lineno
        rows.append(row)
    return rows


def _csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _true(value: str) -> bool:
    return str(value).strip().lower() in {"true", "1", "yes"}


def _num(value: float) -> str:
    """Decimal that round-trips an integer count and a half.

    Six significant digits turn 1012128 into 1012130.
    """
    number = float(value)
    if number.is_integer():
        return str(int(number))
    return format(number, ".10g")


class _Entry:
    def __init__(
        self,
        suite: str,
        problem: str,
        entry: str,
        fields: dict[str, str],
        source: dict,
    ):
        self.suite = suite
        self.problem = problem
        self.entry = entry
        self.fields = fields
        self.source = source
        self.runs: list[tuple[int, bool]] = []
        self.tuning = ""
        self.cap: int | None = None

    def add(self, calls: int, ok: bool) -> None:
        self.runs.append((int(calls), bool(ok)))


def _record(root: Path, item: _Entry) -> dict:
    ok = [calls for calls, good in item.runs if good]
    n = len(item.runs)
    fields = dict(item.fields)
    if ok:
        fields["force_calls"] = str(half_even(sum(ok) / len(ok)))
        fields["force_calls_median"] = _num(statistics.median(ok))
        fields["force_calls_min"] = str(min(ok))
        fields["force_calls_max"] = str(max(ok))
    fields["nfailed"] = str(n - len(ok))
    order = [
        "force_calls",
        "force_calls_median",
        "force_calls_min",
        "force_calls_max",
        "nfailed",
        "date",
        "algorithm",
        "code",
        "code_version",
        "contributor",
    ]
    lines: list[str] = []
    for key in order:
        if key in fields:
            lines.append(f"{key} {fields[key]}")
            if key == "force_calls":
                lines.append(f"average over {n}")
    text = "\n".join(lines) + "\n"
    rel = Path("website") / item.suite / item.problem / item.entry / "benchmark.dat"
    target = root / "archive" / "entries" / item.suite / item.problem / item.entry
    target.mkdir(parents=True, exist_ok=True)
    (target / "benchmark.dat").write_text(text, encoding="utf-8")
    (target / "comments.txt").write_text(item.source["note"] + "\n", encoding="utf-8")
    record = {
        "commit": item.source["revision"],
        "duplicates": [],
        "entry": item.entry,
        "fields": fields,
        "path": rel.as_posix(),
        "problem": item.problem,
        "runs": n,
        "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "source": {
            "repository": item.source["repository"],
            "revision": item.source["revision"],
            "file": item.source["file"],
            "file_sha256": item.source["file_sha256"],
        },
        "suite": item.suite,
        "text": text.rstrip("\n"),
    }
    cap = item.cap
    if cap is not None and ok and max(ok) > cap:
        cap = None
    if cap is not None:
        record["cap"] = cap
    if item.tuning:
        record["tuning"] = item.tuning
    return record


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _source(root: Path, repository: str, revision: str, rel: str, note: str) -> dict:
    return {
        "repository": repository,
        "revision": revision,
        "file": rel,
        "file_sha256": _sha(root / PUBLISHED / rel),
        "note": note,
    }


def _fields(code: str, version: str, algorithm: str, date: str) -> dict[str, str]:
    return {
        "date": date,
        "algorithm": algorithm,
        "code": code,
        "code_version": version,
        "contributor": "Rohit Goswami",
    }


SMALL_MOLECULES = (
    ("data_gprd.csv", "eon-gprd", "eOn", "178bffb7d438", "gaussian process dimer"),
    ("data_idimer_cgrot_lbfgs.csv", "eon-idimer", "eOn", "178bffb7d438", "improved dimer"),
    ("data_sella.csv", "sella", "Sella", "29e059e5230e", "sella order 1"),
)


def _force_stop(root: Path, problem: str) -> float:
    """Force stop stated by a small-molecule problem, in eV/Angstrom."""
    path = root / "problems" / "tsopt" / f"{problem}.toml"
    record = tomllib.loads(path.read_text(encoding="utf-8"))
    return float(record["convergence"]["force_norm"])


def _above_stop(row: dict[str, str], stop: float) -> bool:
    """True when the recorded saddle force is above the problem stop.

    A blank force does not override the source flag. The improved-dimer
    column is a log field, and a missing Sella force is a missing run.
    """
    raw = str(row.get("saddle_fmax") or "").strip()
    if not raw or raw.lower() in {"nan", "none"}:
        return False
    try:
        force = float(raw)
    except ValueError:
        return False
    return force > stop


def _small_molecules(root: Path) -> list[_Entry]:
    out: list[_Entry] = []
    for name, entry, code, version, method in SMALL_MOLECULES:
        rel = f"tsopt/small-molecules/{name}"
        rows = _csv(root / PUBLISHED / rel)
        for spin in ("singlets", "doublets"):
            problem = f"small-molecules-{spin}"
            stop = _force_stop(root, problem)
            src = _source(
                root,
                GPR_SELLA,
                GPR_SELLA_REV,
                rel,
                "Goswami et al. 2025, arXiv:2505.12519, Materials Cloud Archive 2025.87. "
                "NWChem Hartree-Fock/3-21G. Success is the source flag, "
                f"and a recorded saddle force above {stop:g} eV/Angstrom is a failure.",
            )
            item = _Entry(
                "tsopt",
                problem,
                entry,
                _fields(code, version, method, "18 May 2025"),
                src,
            )
            for row in rows:
                if row["spin"] != spin:
                    continue
                ok = _true(row["success"]) and not _above_stop(row, stop)
                item.add(int(float(row["pes_calls"])), ok)
            out.append(item)
    return out


H2H_ARMS = {
    "ase_dimer": ("ASE", "3.26.0", "dimer"),
    "geometric_neb": ("geomeTRIC", "1.1.1", "neb"),
    "geometric_ts": ("geomeTRIC", "1.1.1", "transition state"),
    "pysis_dimer": ("pysisyphus", "1.0.0", "dimer"),
    "pysis_prfo": ("pysisyphus", "1.0.0", "p-rfo"),
    "sella": ("Sella", "2.6.0", "sella order 1"),
    "gpridge": ("GPRidge", "c555918f7", "band and dimer"),
}
PANELS = {"baker": "baker-chan", "birkholz": "birkholz-schlegel"}


def _uma(root: Path) -> list[_Entry]:
    out: list[_Entry] = []
    base = "double-ended-saddle-search/uma"
    for arm, (code, version, method) in H2H_ARMS.items():
        rel = f"{base}/h2h/{arm}.csv"
        rows = _csv(root / PUBLISHED / rel)
        for panel, problem in PANELS.items():
            src = _source(
                root,
                GPRIDGE_RUNS,
                GPRIDGE_RUNS_REV,
                rel,
                "UMA-S-1.1 omol head-to-head. Force stop 0.0514 eV/Angstrom, wall 600 s. "
                "Success is the source accepted flag.",
            )
            item = _Entry(
                "double-ended-saddle-search",
                problem,
                f"h2h-{arm}",
                _fields(code, version, method, "12 Nov 2026"),
                src,
            )
            for row in rows:
                if row["panel"] != panel:
                    continue
                calls = row.get("force_calls") or "0"
                item.add(int(float(calls)), _true(row["accepted"]))
            out.append(item)
    for version, date in (("1.5.1", "21 Dec 2026"), ("1.1.1", "9 Dec 2026")):
        rel = f"{base}/gpridge-{version}/summary.json"
        data = json.loads((root / PUBLISHED / rel).read_text(encoding="utf-8"))
        for name, block in sorted(data["module_search"].items()):
            if "mod-" in name:
                continue
            panel = "baker" if "baker" in name else "birkholz" if "birkholz" in name else ""
            if not panel:
                continue
            mode = block["linalg_mode"]
            src = _source(
                root,
                GPRIDGE_RUNS,
                GPRIDGE_RUNS_REV,
                rel,
                f"GPRidge {version} release record on UMA-S-1.1 omol. "
                "Search calls per reaction.",
            )
            item = _Entry(
                "double-ended-saddle-search",
                PANELS[panel],
                f"gpridge-{version}-{mode}",
                _fields("GPRidge", version, f"band and dimer linalg_mode={mode}", date),
                src,
            )
            for _label, case in sorted(block["cases"].items()):
                calls = [int(c) for c in case["calls"]]
                passed = int(case["passed"])
                for index, count in enumerate(calls):
                    item.add(count, index < passed)
            out.append(item)
    return out


# cluster_search ships with recommended=True, so that preset is default.
# for_cluster is the other preset. The Morse length arm rescales the
# recommended preset to the pair minimum. Plain basin hopping is not
# that shipped preset.
ANNEAL_TUNING = {
    "recommended": "default",
    "reduced": "default",
    "for_cluster": "for_cluster",
    "length": "pair length scale",
    "plain_bh": "plain basin hopping",
}


ANNEAL_CODES = {
    "anneal": ("anneal", "cluster preset"),
    "recommended": ("anneal", "recommended"),
    "for_cluster": ("anneal", "for_cluster"),
    "ase_bh": ("ASE", "basin hopping"),
    "ase_mh": ("ASE", "minima hopping"),
    "gmin": ("GMIN", "basin hopping"),
    "abcluster": ("ABCluster", "artificial bee colony"),
    "full": ("anneal", "full"),
    "plain_bh": ("anneal", "plain basin hopping"),
    "length": ("anneal", "recommended_for_pair"),
    "reduced": ("anneal", "recommended reduced units"),
}

ANNEAL_SOURCES = (
    ("bench_paper-0120_rows.csv", "code", "paper-0120", "0.12.0", "14 Nov 2026"),
    ("bench_gmin-panel_rows.csv", "code", "gmin-panel", "", "17 Nov 2026"),
    ("bench_morse-gmin_seeds.csv", "code", "morse-gmin", "", "14 Nov 2026"),
    ("bench_morse-panel_seeds.csv", "code", "morse-panel", "", "14 Nov 2026"),
    ("bench_ase-lj55_rows.csv", "arm", "ase-lj55", "", "17 Nov 2026"),
    ("bench_ase-nonlj_rows.csv", "arm", "ase-nonlj", "", "17 Nov 2026"),
    ("paper_jctc_data_lj55_lj98_seeds.csv", "arm", "jctc-lj55", "", "14 Nov 2026"),
    ("data_morse6_hits.csv", "arm", "morse6", "", "14 Nov 2026"),
)


def _anneal_problem(system: str) -> str | None:
    if system == "lj55":
        return "lj55"
    if system in MORSE_SYSTEMS:
        return f"morse-{system}"
    return None


def _anneal(root: Path) -> list[_Entry]:
    out: list[_Entry] = []
    for name, arm_key, tag, release, date in ANNEAL_SOURCES:
        rel = f"globalopt/anneal/{name}"
        rows = _csv(root / PUBLISHED / rel)
        groups: dict[tuple[str, str, str, str], list[dict]] = defaultdict(list)
        for row in rows:
            system = row.get("system") or f"m{row['size']}r{row['rho']}"
            arm = row[arm_key]
            revision = row.get("code_revision") or ""
            budget = row.get("budget") or row.get("ceiling") or "100000"
            groups[(system, arm, revision, budget)].append(row)
        for (system, arm, revision, budget), group in sorted(groups.items()):
            problem = _anneal_problem(system)
            if problem is None or arm not in ANNEAL_CODES:
                continue
            code, method = ANNEAL_CODES[arm]
            version = release or (revision[:12] if revision else tag)
            # Morse panels name this GMIN revision. The JCTC file does not.
            if code == "GMIN" and not revision and tag != "jctc-lj55":
                version = "aac1548a8aec"
            if code == "ASE" and tag == "ase-lj55":
                # The panel states ASE 3.29 constructor defaults.
                # The revision stays in the version so the two rows do not collapse.
                version = f"3.29 {revision[:12]}" if revision else "3.29"
            src = _source(
                root,
                ANNEAL,
                ANNEAL_REV,
                rel,
                f"anneal {tag} panel. Budget {budget} calls. "
                "A hit is within 0.001 of the Cambridge minimum.",
            )
            item = _Entry(
                "globalopt",
                problem,
                f"{tag}-{arm}-{revision[:8] or 'unrecorded'}",
                _fields(code, version, method, date),
                src,
            )
            item.tuning = ANNEAL_TUNING.get(arm, "")
            try:
                item.cap = int(float(budget))
            except ValueError:
                item.cap = None
            # A panel copies a finished seed and does not run it again.
            # The same seed and the same call count are one start.
            seen: set[tuple] = set()
            for row in group:
                hit = _true(row["hit"])
                calls = row.get("evals_to_hit") or row.get("hit_call") or ""
                if not hit or not calls:
                    calls = row.get("charged") or row.get("calls") or budget
                counted = int(float(calls))
                seed = row.get("seed") or ""
                mark = (seed, hit, counted)
                if seed and mark in seen:
                    continue
                if seed:
                    seen.add(mark)
                item.add(counted, hit)
            out.append(item)
    _mark_distinct_gmin_panel(out)
    return out


def _mark_distinct_gmin_panel(items: list[_Entry]) -> None:
    """Name a gmin-panel GMIN row when another panel recorded different starts.

    Identical starts stay one row.
    """

    def same_method(item: _Entry) -> tuple:
        return (
            item.problem,
            item.fields.get("code"),
            item.fields.get("code_version"),
            item.fields.get("algorithm"),
            item.cap,
        )

    for item in items:
        if item.fields.get("code") != "GMIN" or not item.entry.startswith("gmin-panel-"):
            continue
        key = same_method(item)
        siblings = [other for other in items if other is not item and same_method(other) == key]
        if any(sorted(other.runs) != sorted(item.runs) for other in siblings):
            item.tuning = "gmin panel"


def build(root: Path) -> list[dict]:
    """Reduce every published record and write ``oracle/published.jsonl``."""
    root = Path(root)
    items = _small_molecules(root) + _uma(root) + _anneal(root)
    rows = [_record(root, item) for item in items if item.runs]
    rows.sort(key=lambda row: (row["suite"], row["problem"], row["entry"]))
    ledger = root / LEDGER
    ledger.write_text(
        "".join(json.dumps(row, sort_keys=True) + "\n" for row in rows),
        encoding="utf-8",
    )
    return rows


if __name__ == "__main__":
    build(Path(sys.argv[1] if len(sys.argv) > 1 else "."))
