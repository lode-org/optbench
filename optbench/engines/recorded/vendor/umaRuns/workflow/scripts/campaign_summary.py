# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Reduce a campaign's per-cell records to the numbers a paper quotes.

Every cell is counted, converged or not. A mean that silently drops the
cells a method could not finish describes a subset chosen by the
method's own failures, so the totals here always carry the denominator
they were taken over, and the unconverged labels are named rather than
summarised away.

Both barrier directions are reported where a campaign has them. A saddle
sits between two minima and one number does not locate it: the forward
and reverse barriers together say which pair of basins the search
actually connected.

A single-ended search reports no barrier, because it never sees the two
minima. It reports the absolute saddle energy instead, which is the
quantity that can be compared against a reference saddle evaluated on
the same potential, so the two campaign shapes are summarised side by
side rather than forced into one column.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import statistics
import sys


def normalize(row: dict) -> dict:
    """Map native stage records onto the shared campaign report schema."""
    if not isinstance(row.get("case"), dict):
        return row
    stages = [row[name] for name in ("band", "dimer") if name in row]
    calls = [stage.get("calls") for stage in stages]
    total = row.get("search_calls")
    if total is None and calls and all(isinstance(n, (int, float)) for n in calls):
        total = sum(calls)
    validation = row.get("validation", {})
    status = row.get(
        "status", "finished" if validation or row.get("error") else "running"
    )
    reason = row.get("error")
    if not reason and not row.get("passed"):
        reason = (
            f"converged={row.get('converged', False)}, "
            f"index={validation.get('n_imaginary')}, "
            f"reference_delta_eV={row.get('identity', {}).get('delta_eV')}"
        )
    return {
        **row,
        "label": row["case"]["label"],
        "ok": bool(row.get("passed")),
        "status": status,
        "reason": reason,
        "total_calls": total,
        "calls": calls[-1] if calls else None,
        "wall_s": row.get(
            "search_wall_s", sum(stage.get("wall_s", 0) for stage in stages)
        ),
        "saddle_energy_eV": validation.get("energy_eV"),
    }


def load(root: pathlib.Path) -> list[dict]:
    rows = []
    sources = {}
    for f in sorted(root.rglob("result.json")):
        try:
            row = normalize(json.loads(f.read_text()))
            label = row.get("label")
            if label in sources:
                raise ValueError(f"duplicate case {label}: {sources[label]} and {f}")
            sources[label] = f
            rows.append(row)
        except (OSError, json.JSONDecodeError) as exc:
            print(f"  unreadable {f}: {exc}", file=sys.stderr)
    return rows


def summarise(rows: list[dict], name: str, expected: int | None = None) -> dict:
    done = [r for r in rows if r.get("ok") and r.get("converged")]
    pending = [r for r in rows if r.get("status") == "running"]
    failed = [
        r
        for r in rows
        if r.get("status") != "running" and not (r.get("ok") and r.get("converged"))
    ]

    # A cell that needed a staging band to place its guess records the
    # band's calls too, and the cost of that arm is both halves: quoting
    # the refinement alone prices half the method.
    def _cost(r):
        if isinstance(r.get("total_calls"), (int, float)):
            return r["total_calls"]
        return r.get("calls")

    calls = [_cost(r) for r in done if isinstance(_cost(r), (int, float))]
    walls = [r["wall_s"] for r in done if isinstance(r.get("wall_s"), (int, float))]

    out = {
        "campaign": name,
        "cells": expected if expected is not None else len(rows),
        "recorded": len(rows),
        "unrecorded": max(0, (expected or len(rows)) - len(rows)),
        "converged": len(done),
        "running": sorted(r.get("label", "?") for r in pending),
        "unconverged": sorted(r.get("label", "?") for r in failed),
        "reasons": {r.get("label", "?"): str(r.get("reason"))[:120] for r in failed},
    }
    measured_costs = [
        _cost(row) for row in rows if isinstance(_cost(row), (int, float))
    ]
    out["all_recorded_calls"] = sum(measured_costs)
    out["calls_recorded_cells"] = len(measured_costs)
    out["calls_lower_bound"] = any(
        row.get("search_calls_lower_bound", False) for row in rows
    )
    if calls:
        out["calls_mean"] = round(statistics.fmean(calls), 1)
        out["calls_median"] = round(statistics.median(calls), 1)
        out["calls_min"] = min(calls)
        out["calls_max"] = max(calls)
    if walls:
        out["wall_s_mean"] = round(statistics.fmean(walls), 1)
        out["wall_s_total"] = round(sum(walls), 1)
    out["per_cell"] = [
        {
            "label": r.get("label"),
            "calls": _cost(r),
            "calls_lower_bound": r.get("search_calls_lower_bound", False),
            "forward_eV": r.get("forward_barrier_eV"),
            "reverse_eV": r.get("reverse_barrier_eV"),
            "saddle_eV": r.get("saddle_energy_eV"),
            "status": r.get("status", "finished"),
            "wall_s": r.get("wall_s"),
            "converged": bool(r.get("ok") and r.get("converged")),
        }
        for r in sorted(rows, key=lambda x: str(x.get("label")))
    ]
    out["reports_barriers"] = any(c["forward_eV"] is not None for c in out["per_cell"])
    return out


def summarise_mpi(roots: list[pathlib.Path]) -> list[dict]:
    """Compare certified full pipelines with identical inputs and runtime hashes."""
    grouped = {}
    rank_counts = set()
    for root in roots:
        for row in load(root):
            ranks = row.get("execution", {}).get("mpi_ranks")
            if not isinstance(ranks, int) or ranks < 1:
                raise ValueError(f"{root}: scaling requires explicit MPI rank counts")
            rank_counts.add(ranks)
            key = (row["case"]["set"], row["label"])
            grouped.setdefault(key, {}).setdefault(ranks, []).append((root, row))
    reports = []
    for (dataset, label), by_rank in sorted(grouped.items()):
        problems = []
        signatures = set()
        measurements = []
        for ranks in sorted(rank_counts):
            samples = by_rank.get(ranks, [])
            if not samples:
                problems.append(f"missing {ranks}-rank samples")
            for root, row in samples:
                if not row.get("passed"):
                    problems.append(f"{root}: saddle certificate failed or missing")
                if row.get("reused_band"):
                    problems.append(f"{root}: band was reused")
                if row.get("search_calls_lower_bound"):
                    problems.append(f"{root}: search calls are incomplete")
                if row.get("execution", {}).get("accelerator") not in ("cpu", "gpu"):
                    problems.append(f"{root}: hardware selection is not recorded")
                if not row.get("binaries") or not row.get("inputs"):
                    problems.append(f"{root}: input or runtime provenance is missing")
                for field in ("pipeline_wall_s", "search_wall_s"):
                    if not isinstance(row.get(field), (int, float)) or row[field] <= 0:
                        problems.append(f"{root}: missing positive {field}")
                signatures.add(
                    json.dumps(
                        {
                            "case": row["case"],
                            "settings": row["settings"],
                            "binaries": row.get("binaries"),
                            "accelerator": row.get("execution", {}).get("accelerator"),
                            "inputs": sorted(row.get("inputs", {}).values()),
                            "validation_source_sha256": row.get(
                                "validation_run", {}
                            ).get("source_sha256"),
                            "runtime": {
                                stage: row[stage].get("runtime_sha256")
                                for stage in ("band", "dimer")
                                if stage in row
                            },
                        },
                        sort_keys=True,
                    )
                )

            def median(field):
                values = [
                    row[field]
                    for _, row in samples
                    if isinstance(row.get(field), (int, float))
                ]
                return statistics.median(values) if values else None

            measurements.append(
                {
                    "ranks": ranks,
                    "samples": len(samples),
                    "certified": sum(bool(row.get("passed")) for _, row in samples),
                    "pipeline_wall_s_median": median("pipeline_wall_s"),
                    "search_wall_s_median": median("search_wall_s"),
                    "search_calls": [row.get("search_calls") for _, row in samples],
                    "total_oracle_calls": [
                        row.get("total_oracle_calls") for _, row in samples
                    ],
                    "sources": [str(root) for root, _ in samples],
                }
            )
        if len(signatures) != 1:
            problems.append("inputs, settings or runtime differ between samples")
        baseline = next((m for m in measurements if m["ranks"] == 1), None)
        if baseline is None:
            problems.append("missing MPI rank-one baseline")
        for measured in measurements:
            measured["pipeline_speedup"] = None
            measured["pipeline_efficiency"] = None
            measured["search_speedup"] = None
            if not problems:
                speedup = (
                    baseline["pipeline_wall_s_median"]
                    / measured["pipeline_wall_s_median"]
                )
                measured["pipeline_speedup"] = speedup
                measured["pipeline_efficiency"] = speedup / measured["ranks"]
                measured["search_speedup"] = (
                    baseline["search_wall_s_median"] / measured["search_wall_s_median"]
                )
        reports.append(
            {
                "set": dataset,
                "label": label,
                "comparison_issues": problems,
                "measurements": measurements,
            }
        )
    return reports


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--root",
        type=pathlib.Path,
        required=True,
        help="campaign directory containing per-case result.json records",
    )
    ap.add_argument("--name", required=True)
    ap.add_argument(
        "--expected", type=int, help="full dataset size, including unrecorded cells"
    )
    ap.add_argument("--out", type=pathlib.Path)
    ap.add_argument(
        "--mpi-root",
        type=pathlib.Path,
        action="append",
        default=[],
        help="additional fixed-input MPI campaigns to compare with --root",
    )
    a = ap.parse_args()

    rows = load(a.root)
    if not rows:
        print(f"no records under {a.root}", file=sys.stderr)
        return 1
    if a.expected is not None and a.expected < len(rows):
        ap.error("--expected is smaller than the number of recorded cells")
    doc = summarise(rows, a.name, a.expected)
    if a.mpi_root:
        doc["mpi_scaling"] = summarise_mpi([a.root, *a.mpi_root])

    print(f"{doc['campaign']}: {doc['converged']} of {doc['cells']} converged")
    if doc["unrecorded"]:
        print(f"  {doc['unrecorded']} cells have no record")
    bound = ">=" if doc["calls_lower_bound"] else ""
    print(
        f"  all recorded search calls: {bound}{doc['all_recorded_calls']} "
        f"across {doc['calls_recorded_cells']} cells, including failures"
    )
    if "calls_mean" in doc:
        print(
            f"  oracle calls: mean {doc['calls_mean']}, "
            f"median {doc['calls_median']}, "
            f"range {doc['calls_min']} to {doc['calls_max']} "
            f"(over the {doc['converged']} converged)"
        )
    if doc["running"]:
        print(f"  running: {', '.join(doc['running'])}")
    if doc["unconverged"]:
        print(f"  did not converge: {', '.join(doc['unconverged'])}")

    def num(v, w):
        return f"{v:.4f}" if isinstance(v, (int, float)) else "-"

    def call_count(cell):
        if cell["calls"] is None:
            return "-"
        prefix = ">=" if cell["calls_lower_bound"] else ""
        return f"{prefix}{cell['calls']}"

    if doc["reports_barriers"]:
        print(f"  {'label':<26} {'calls':>6} {'fwd eV':>9} {'rev eV':>9}")
        for c in doc["per_cell"]:
            print(
                "  %-26s %6s %9s %9s%s"
                % (
                    c["label"],
                    call_count(c),
                    num(c["forward_eV"], 9),
                    num(c["reverse_eV"], 9),
                    "?"
                    if c["status"] == "running"
                    else (" " if c["converged"] else "*"),
                )
            )
    else:
        print(f"  {'label':<26} {'calls':>6} {'saddle eV':>14}")
        for c in doc["per_cell"]:
            sad = c["saddle_eV"]
            print(
                "  %-26s %6s %14s%s"
                % (
                    c["label"],
                    call_count(c),
                    f"{sad:.4f}" if isinstance(sad, (int, float)) else "-",
                    "?"
                    if c["status"] == "running"
                    else (" " if c["converged"] else "*"),
                )
            )
    if doc["unconverged"]:
        print("  * did not converge")

    if doc["running"]:
        print("  ? running or validating")
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(doc, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
