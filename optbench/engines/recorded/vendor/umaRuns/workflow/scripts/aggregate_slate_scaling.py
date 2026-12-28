#!/usr/bin/env python3
"""Aggregate SLATE thread-scaling run.json records into CSV and markdown summaries."""

from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path

from run_slate_scaling_sample import RUN_FIELDS

METRICS = (
    "factor_s",
    "solve_s",
    "variance_s",
    "refit_s",
    "communication_s",
    "search_s",
    "irc_s",
    "process_wall_s",
    "max_rss_kib",
)
SPEEDUP_METRICS = (
    "factor_s",
    "solve_s",
    "variance_s",
    "refit_s",
    "search_s",
    "process_wall_s",
)


def iqr(values: list[float]) -> float:
    if len(values) < 2:
        return 0.0
    qs = statistics.quantiles(values, n=4, method="inclusive")
    return qs[2] - qs[0]


def write_csv(path: Path, fieldnames: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def build_scaling_rows(runs: list[dict]) -> list[dict]:
    groups: dict[tuple, list[dict]] = defaultdict(list)
    for row in runs:
        groups[
            (
                row["code_revision"],
                row["host"],
                row["system"],
                row["cell_set"],
                row["cell"],
                row["config"],
                row["slot"],
                row["aa_role"],
                int(row["ranks"]),
                int(row["linalg_threads"]),
                row["linalg_mode"],
            )
        ].append(row)

    refs: dict[tuple[str, str, str, str], dict] = {}
    for key, rs in groups.items():
        rev, host, sysname, cs, cell, cfg, slot, aa_role, ranks, threads, mode = key
        if slot == "t1a":
            valid = [r for r in rs if r["returncode"] == 0 and r["stop_reason"] == "converged"]
            if valid:
                refs[(rev, host, sysname, mode)] = {
                    m: statistics.median(float(r[m]) for r in valid if r[m] is not None)
                    for m in SPEEDUP_METRICS
                }
                refs[(rev, host, sysname, mode)]["band_shas"] = {
                    r["band_con_sha256"] for r in valid if r["band_con_sha256"]
                }

    out: list[dict] = []
    for key in sorted(groups.keys(), key=lambda k: (k[3], k[4], k[9], k[6])):
        rev, host, sysname, cs, cell, cfg, slot, aa_role, ranks, threads, mode = key
        rs = groups[key]
        valid = [r for r in rs if r["returncode"] == 0 and r["stop_reason"] == "converged"]
        cores = ranks * threads
        ref = refs.get((rev, host, sysname, mode), {})
        ref_shas = ref.get("band_shas", set())
        shas = sorted({r["band_con_sha256"] for r in valid if r["band_con_sha256"]})
        calls_list = sorted({int(r["calls_to_convergence"]) for r in valid if r["calls_to_convergence"] is not None})
        row: dict[str, object] = {
            "code_revision": rev,
            "host": host,
            "system": sysname,
            "cell_set": cs,
            "cell": cell,
            "config": cfg,
            "slot": slot,
            "aa_role": aa_role,
            "ranks": ranks,
            "linalg_threads": threads,
            "linalg_mode": mode,
            "cores": cores,
            "n_total": len(rs),
            "n_valid": len(valid),
            "all_converged": all(r["converged"] == "yes" for r in rs),
            "all_certified": all(r["certified"] == "yes" for r in rs),
            "calls_to_convergence": ";".join(str(c) for c in calls_list),
            "unique_calls": len(calls_list),
            "barrier_eV": ";".join(sorted({repr(r["barrier_eV"]) for r in valid if r["barrier_eV"] is not None})),
            "true_force_eV_A": ";".join(sorted({repr(r["true_force_eV_A"]) for r in valid if r["true_force_eV_A"] is not None})),
            "unique_band_con_sha256": len(shas),
            "bit_identical_within_arm": len(shas) == 1 and len(valid) > 0,
            "bit_identical_to_t1a": len(shas) == 1 and len(ref_shas) == 1 and shas[0] in ref_shas,
        }
        for m in METRICS:
            vals = [float(r[m]) for r in valid if r[m] is not None]
            if not vals:
                continue
            med = statistics.median(vals)
            spread = iqr(vals)
            row[f"{m}_median"] = round(med, 6)
            row[f"{m}_min"] = round(min(vals), 6)
            row[f"{m}_max"] = round(max(vals), 6)
            row[f"{m}_iqr"] = round(spread, 6)
            row[f"{m}_rel_iqr"] = round(spread / med, 6) if med > 0 else 0.0
            if m in SPEEDUP_METRICS and m in ref and med > 0:
                base = ref[m]
                speedup = base / med
                row[f"{m}_ratio_vs_1t"] = round(med / base, 6)
                row[f"{m}_speedup"] = round(speedup, 6)
                row[f"{m}_efficiency"] = round(speedup / cores, 6)
            if m in ("factor_s", "solve_s"):
                per_call = [
                    float(r[m]) / int(r["calls_to_convergence"])
                    for r in valid
                    if r[m] is not None and r["calls_to_convergence"]
                ]
                if per_call:
                    row[f"{m}_per_call_median"] = round(statistics.median(per_call), 6)
        out.append(row)
    return out


def build_summary_rows(runs: list[dict]) -> list[dict]:
    out = []
    for r in runs:
        out.append(
            {
                "code_revision": r["code_revision"],
                "host": r["host"],
                "system": r["system"],
                "config": r["config"],
                "ranks": r["ranks"],
                "trial": r["round"],
                "wall_internal_s": r["search_s"],
                "wall_external_s": r["process_wall_s"],
                "evals": r["calls_to_convergence"],
                "accurate_calls": r["calls_with_validation"],
                "accurate_wall_s": r["oracle_s"],
                "gp_optimize_wall_s": r["refit_s"],
                "gp_fixed_theta_refresh_wall_s": 0.0,
                "gp_predict_wall_s": r["predict_s"],
                "gp_mean_wall_s": "",
                "gp_variance_wall_s": r["variance_s"],
                "gp_mode_wall_s": "",
                "other_control_wall_s": r["other_s"],
                "endpoint_eV": r["barrier_eV"],
                "rc": r["returncode"],
                "factor_s": r["factor_s"],
                "solve_s": r["solve_s"],
                "max_rss_kib": r["max_rss_kib"],
                "band_con_sha256": r["band_con_sha256"],
            }
        )
    return out


def render_md(scaling_rows: list[dict]) -> str:
    lines = [
        "# SLATE thread-scaling benchmark summary",
        "",
        "| cell | slot | threads | n | factor med (s) | ratio vs 1t | eff | solve med (s) | ratio vs 1t | eff | search med (s) | wall med (s) | peak RSS (MiB) | calls | bit-id arm / t1a |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in scaling_rows:
        rss_mib = round(float(r["max_rss_kib_median"]) / 1024.0, 1) if "max_rss_kib_median" in r else ""
        lines.append(
            f"| {r['cell_set']}/{r['cell']} | {r['slot']} | {r['linalg_threads']} | {r['n_valid']}/{r['n_total']} | "
            f"{r.get('factor_s_median', '')} | {r.get('factor_s_ratio_vs_1t', '')} | {r.get('factor_s_efficiency', '')} | "
            f"{r.get('solve_s_median', '')} | {r.get('solve_s_ratio_vs_1t', '')} | {r.get('solve_s_efficiency', '')} | "
            f"{r.get('search_s_median', '')} | {r.get('process_wall_s_median', '')} | {rss_mib} | "
            f"{r['calls_to_convergence']} | {r['bit_identical_within_arm']}/{r['bit_identical_to_t1a']} |"
        )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", nargs="+", type=Path, required=True)
    parser.add_argument("--runs-csv", type=Path, required=True)
    parser.add_argument("--scaling-csv", type=Path, required=True)
    parser.add_argument("--summary-csv", type=Path, required=True)
    parser.add_argument("--summary-md", type=Path, required=True)
    args = parser.parse_args()

    runs = [json.loads(p.read_text()) for p in args.inputs]
    runs.sort(key=lambda r: (r["cell_set"], r["cell"], int(r["round"]), int(r["order_index"])))

    if not args.runs_csv.exists():
        write_csv(args.runs_csv, RUN_FIELDS, runs)
    else:
        with args.runs_csv.open(newline="") as handle:
            existing = list(csv.DictReader(handle))
        existing_keys = {(r["system"], r["config"], str(r["ranks"]), str(r["round"])) for r in existing}
        expected_keys = {(r["system"], r["config"], str(r["ranks"]), str(r["round"])) for r in runs}
        if existing_keys != expected_keys:
            missing = expected_keys - existing_keys
            raise RuntimeError(f"{args.runs_csv}: mismatch with run.json inputs (missing {len(missing)})")
    scaling = build_scaling_rows(runs)
    scaling_fields = []
    for row in scaling:
        for k in row:
            if k not in scaling_fields:
                scaling_fields.append(k)
    write_csv(args.scaling_csv, scaling_fields, scaling)

    summary = build_summary_rows(runs)
    summary_fields = list(summary[0].keys()) if summary else ["system", "config", "ranks", "trial"]
    write_csv(args.summary_csv, summary_fields, summary)
    args.summary_md.write_text(render_md(scaling))


if __name__ == "__main__":
    main()
