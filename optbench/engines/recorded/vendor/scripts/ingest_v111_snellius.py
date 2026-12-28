#!/usr/bin/env python3
"""Ingest and verify Snellius GPRidge v1.1.1 benchmark records.

Parses:
  - CUDA 13 cuSOLVER benchmarks (H100 / A100)
  - Kokkos device-resident molecular posterior records (H100 / A100 vs host)
  - EasyBuild/EESSI module saddle-search records (mod-host, mod-h100-cpu,
    mod-h100-gpu, mod-a100-cuda)
  - Headline Baker-24 and Birkholz-20 (3 reps, 4 ranks x 2 threads) boards
  - Pt(111) heptamer + island OptBench periodic boards
  - Distributed ScaLAPACK strong scaling (n=24576, 1..192 ranks)

Enforces no-regression bars against the archived GPRidge v0.5.0 publication:
  - Baker-24: 24/24 accepted, search calls <= 1215
  - Birkholz-20: 20/20 accepted, search calls <= 1846
  - Pt(111): heptamer 13/13 median <= 30; island 59/59 median <= 23
  - Kokkos CUDA runs: 0 host fallbacks, execution == Cuda
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
from collections import defaultdict
from pathlib import Path

NO_REGRESSION = {
    "baker_max_calls": 1215,
    "baker_cells": 24,
    "birkholz_max_calls": 1846,
    "birkholz_cells": 20,
    "pt_heptamer_cells": 13,
    "pt_heptamer_median": 30,
    "pt_island_cells": 59,
    "pt_island_median": 23,
}

CUSOLVER_LINE = re.compile(
    r"n=(?P<n>\d+)\s+"
    r"eigh_gpu=(?P<eigh_gpu>[0-9.eE+-]+)\s+"
    r"novec_gpu=(?P<novec_gpu>[0-9.eE+-]+)\s+"
    r"eigh_cpu=(?P<eigh_cpu>[^\s]+)\s+"
    r"chol_gpu=(?P<chol_gpu>[0-9.eE+-]+)\s+"
    r"chol_cpu=(?P<chol_cpu>[0-9.eE+-]+)\s+"
    r"eig_diff=(?P<eig_diff>[^\s]+)\s+"
    r"chol_diff=(?P<chol_diff>[0-9.eE+-]+)\s+"
    r"scratch_mib=(?P<scratch_mib>[0-9.eE+-]+)"
)


def _parse_opt_float(text: str) -> float | None:
    low = text.strip().lower()
    if low in ("null", "none", "na", "n/a", "nan", "-"):
        return None
    val = float(text)
    return None if val != val else val


def parse_cusolver(path: Path) -> list[dict]:
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        m = CUSOLVER_LINE.search(line)
        if not m:
            continue
        eigh_cpu = _parse_opt_float(m.group("eigh_cpu"))
        eig_diff = _parse_opt_float(m.group("eig_diff"))
        # Legacy drivers emitted 0.0 as a sentinel when host eigensolve was skipped at n >= 3072.
        n_val = int(m.group("n"))
        if n_val >= 3072 and eigh_cpu == 0.0 and eig_diff == 0.0:
            eigh_cpu = None
            eig_diff = None
        rows.append(
            {
                "n": n_val,
                "eigh_gpu_s": float(m.group("eigh_gpu")),
                "novec_gpu_s": float(m.group("novec_gpu")),
                "eigh_cpu_s": eigh_cpu,
                "chol_gpu_s": float(m.group("chol_gpu")),
                "chol_cpu_s": float(m.group("chol_cpu")),
                "eig_diff": eig_diff,
                "chol_diff": float(m.group("chol_diff")),
                "scratch_mib": float(m.group("scratch_mib")),
            }
        )
    return sorted(rows, key=lambda r: r["n"])


def parse_resident_dir(directory: Path) -> list[dict]:
    """Summarize device vs host-multicore conditioning & gradient wall times."""
    grouped: dict[tuple[int, int], dict[str, list[dict]]] = defaultdict(lambda: defaultdict(list))
    pat = re.compile(r"^(device|host\d+)-a(\d+)-g(\d+)-rep(\d+)\.json$")
    for f in sorted(directory.glob("*.json")):
        m = pat.match(f.name)
        if not m:
            continue
        kind, atoms, geoms, _rep = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
        payload = json.loads(f.read_text(encoding="utf-8"))
        bucket = "device" if kind == "device" else ("host1" if kind == "host1" else "host_mc")
        grouped[(atoms, geoms)][bucket].append(payload)

    def _cond(d: dict) -> float:
        for k in ("conditioning_seconds", "condition_seconds", "cond_seconds", "fit_seconds"):
            if k in d:
                return float(d[k])
        raise KeyError(f"No conditioning time key in {sorted(d.keys())}")

    def _grad(d: dict) -> float:
        for k in ("gradient_seconds", "grad_seconds", "log_marginal_grad_seconds"):
            if k in d:
                return float(d[k])
        raise KeyError(f"No gradient time key in {sorted(d.keys())}")

    rows = []
    for (atoms, geoms), buckets in sorted(grouped.items(), key=lambda kv: (kv[0][1] * (3 * kv[0][0] + 1), kv[0])):
        order = geoms * (3 * atoms + 1)
        row: dict = {"atoms": atoms, "geometries": geoms, "order": order}
        if buckets.get("device"):
            row["device_execution"] = sorted({str(x.get("execution", "")) for x in buckets["device"]})
            row["device_cond_s"] = round(statistics.median(_cond(x) for x in buckets["device"]), 6)
            row["device_grad_s"] = round(statistics.median(_grad(x) for x in buckets["device"]), 6)
            if "prediction_seconds" in buckets["device"][0]:
                row["device_pred_s"] = round(
                    statistics.median(float(x["prediction_seconds"]) for x in buckets["device"]), 6
                )
            row["device_reps"] = len(buckets["device"])
        if buckets.get("host_mc"):
            row["host_execution"] = sorted({str(x.get("execution", "")) for x in buckets["host_mc"]})
            row["host_cond_s"] = round(statistics.median(_cond(x) for x in buckets["host_mc"]), 6)
            row["host_grad_s"] = round(statistics.median(_grad(x) for x in buckets["host_mc"]), 6)
            if "prediction_seconds" in buckets["host_mc"][0]:
                row["host_pred_s"] = round(
                    statistics.median(float(x["prediction_seconds"]) for x in buckets["host_mc"]), 6
                )
            row["host_reps"] = len(buckets["host_mc"])
        if buckets.get("host1"):
            row["host1_cond_s"] = round(statistics.median(_cond(x) for x in buckets["host1"]), 6)
            row["host1_grad_s"] = round(statistics.median(_grad(x) for x in buckets["host1"]), 6)
        if "device_cond_s" in row and "host_cond_s" in row and row["device_cond_s"] > 0:
            row["cond_speedup_vs_host_mc"] = round(row["host_cond_s"] / row["device_cond_s"], 2)
        if "device_grad_s" in row and "host_grad_s" in row and row["device_grad_s"] > 0:
            row["grad_speedup_vs_host_mc"] = round(row["host_grad_s"] / row["device_grad_s"], 2)
        rows.append(row)
    return rows


def parse_module_search_protocol(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    by_label: dict[str, list[dict]] = defaultdict(list)
    for row in data.get("runs", []):
        by_label[row["label"]].append(row)
    summary = {}
    cuda_executions: set[str] = set()
    for label, reps in sorted(by_label.items()):
        for r in reps:
            for entry in r.get("residency", []):
                for line in entry.get("lines", []):
                    m = re.search(r"Device posterior: execution (\w+)", line)
                    if m:
                        cuda_executions.add(m.group(1))
        summary[label] = {
            "reps": len(reps),
            "passed": sum(1 for r in reps if r["passed"]),
            "median_calls": statistics.median(r["search_calls"] for r in reps),
            "calls": [r["search_calls"] for r in reps],
            "median_search_wall_s": round(statistics.median(r["search_wall_s"] for r in reps), 3),
            "median_pipeline_wall_s": round(statistics.median(r["pipeline_wall_s"] for r in reps), 3),
            "host_fallbacks": sum(int(r.get("host_fallbacks", 0)) for r in reps),
            "device_fits": sum(int(r.get("device_fits", 0)) for r in reps),
        }
    backends = data.get("backends", [])
    total_fallbacks = sum(c["host_fallbacks"] for c in summary.values())
    is_cuda = any("cuda" in str(b).lower() for b in backends)
    return {
        "backend": backends,
        "mpi_ranks": data.get("mpi_ranks"),
        "host_threads": data.get("host_threads"),
        "linalg_mode": data.get("linalg_mode", "default"),
        "oracle_device": data.get("oracle_device"),
        "repetitions": data.get("repetitions"),
        "panels": sorted({c[0] for c in data.get("cases", []) if isinstance(c, list) and c}),
        "device_executions": sorted(cuda_executions),
        "total_host_fallbacks": total_fallbacks,
        "cuda_residency_ok": (not is_cuda) or (total_fallbacks == 0 and cuda_executions == {"Cuda"}),
        "cases": summary,
    }


def check_panel_no_regression(panel: str, parsed: dict) -> dict:
    cases = parsed["cases"]
    n_cases = len(cases)
    n_pass_r1 = sum(1 for c in cases.values() if c["passed"] == c["reps"] and c["reps"] > 0)
    calls_r1 = sum(int(c["calls"][0]) for c in cases.values())
    calls_med = sum(int(round(c["median_calls"])) for c in cases.values())
    wall_total_r1 = round(sum(c["median_pipeline_wall_s"] for c in cases.values()), 3)
    want_cells = NO_REGRESSION[f"{panel}_cells"]
    max_calls = NO_REGRESSION[f"{panel}_max_calls"]
    ok = (n_cases == want_cells) and (n_pass_r1 == want_cells) and (calls_r1 <= max_calls)
    return {
        "panel": panel,
        "linalg_mode": parsed.get("linalg_mode", "default"),
        "cases": n_cases,
        "all_reps_passed": n_pass_r1,
        "rep1_search_calls": calls_r1,
        "median_search_calls": calls_med,
        "v0_5_0_bar_calls": max_calls,
        "delta_calls": calls_r1 - max_calls,
        "wall_total_median_s": wall_total_r1,
        "no_regression_ok": ok,
    }


def parse_pt111(csv_path: Path) -> dict:
    by_key: dict[tuple[str, str], list[dict]] = defaultdict(list)
    with csv_path.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            by_key[(row["set"], row["method"])].append(row)
    out = {}
    for (set_name, method), rows in sorted(by_key.items()):
        ok_rows = [r for r in rows if int(r["success"]) == 1]
        calls = [int(r["calls"]) for r in ok_rows]
        med = statistics.median(calls) if calls else None
        out[f"{set_name}:{method}"] = {
            "passed": len(ok_rows),
            "total": len(rows),
            "median_calls": med,
            "min_calls": min(calls) if calls else None,
            "max_calls": max(calls) if calls else None,
        }
    return out


def parse_strong_dir(directory: Path) -> dict:
    grouped: dict[tuple[str, int], list[dict]] = defaultdict(list)
    for f in sorted(directory.glob("strong-*.jsonl")):
        for line in f.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            grouped[(r["mode"], int(r["nprocs"]))].append(r)
    out: dict[str, list[dict]] = defaultdict(list)
    for (mode, nprocs), rows in sorted(grouped.items()):
        entry: dict = {
            "nprocs": nprocs,
            "nodes": int(rows[0].get("nodes", 1)),
            "samples": len(rows),
            "all_finite": all(bool(r.get("finite_results", True)) for r in rows),
            "within_tolerance": all(r.get("within_tolerance") in (None, True) for r in rows),
        }
        for k in ("t_assemble", "t_cholesky", "t_logdet", "t_solve", "t_trace", "gflops_cholesky_per_node"):
            vals = [float(r[k]) for r in rows if r.get(k) is not None]
            if vals:
                entry[k] = round(statistics.median(vals), 6)
        out[mode].append(entry)
    return dict(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--records", type=Path, required=True, help="Root directory containing benchmark records")
    ap.add_argument("--release-tag", default="v1.1.1", help="Release tag to record in summary JSON (default: v1.1.1)")
    ap.add_argument("--out-json", type=Path, help="Optional path to write consolidated summary JSON")
    args = ap.parse_args()

    summary: dict = {"release_tag": args.release_tag, "cusolver": {}, "resident": {}, "module_search": {}, "panels": {}}
    cu_dir = args.records / "cusolver"
    if cu_dir.is_dir():
        for txt in sorted(cu_dir.glob("*.txt")):
            summary["cusolver"][txt.stem] = parse_cusolver(txt)

    for res_dir in sorted(args.records.glob("resident-*")):
        if res_dir.is_dir():
            summary["resident"][res_dir.name] = parse_resident_dir(res_dir)

    search_dirs = sorted(
        {p.parent for p in args.records.glob("*/protocol.json") if p.parent.is_dir()}
    )
    for search_dir in search_dirs:
        proto = search_dir / "protocol.json"
        parsed = parse_module_search_protocol(proto)
        summary["module_search"][search_dir.name] = parsed
        panels = parsed.get("panels", [])
        n_cases = len(parsed.get("cases", {}))
        if "baker24" in search_dir.name or (panels == ["baker"] and n_cases == NO_REGRESSION["baker_cells"]):
            check = check_panel_no_regression("baker", parsed)
            check["record"] = search_dir.name
            mode = parsed.get("linalg_mode", "default")
            summary["panels"][f"baker_{mode}"] = check
            if mode == "library" or "baker" not in summary["panels"]:
                summary["panels"]["baker"] = check
        elif "birkholz20" in search_dir.name or (panels == ["birkholz"] and n_cases == NO_REGRESSION["birkholz_cells"]):
            check = check_panel_no_regression("birkholz", parsed)
            check["record"] = search_dir.name
            mode = parsed.get("linalg_mode", "default")
            summary["panels"][f"birkholz_{mode}"] = check
            if mode == "library" or "birkholz" not in summary["panels"]:
                summary["panels"]["birkholz"] = check

    pt_csv = args.records / "pt111" / "pt_cells.csv"
    if pt_csv.is_file():
        pt = parse_pt111(pt_csv)
        summary["pt111"] = pt
        hep = pt.get("heptamer:gp_local", {})
        isl = pt.get("island:gp_local", {})
        summary["panels"]["pt111"] = {
            "heptamer_passed": hep.get("passed", 0),
            "heptamer_total": hep.get("total", 0),
            "heptamer_median_calls": hep.get("median_calls"),
            "heptamer_bar": NO_REGRESSION["pt_heptamer_median"],
            "island_passed": isl.get("passed", 0),
            "island_total": isl.get("total", 0),
            "island_median_calls": isl.get("median_calls"),
            "island_bar": NO_REGRESSION["pt_island_median"],
            "no_regression_ok": (
                hep.get("passed") == NO_REGRESSION["pt_heptamer_cells"]
                and hep.get("median_calls") is not None
                and hep["median_calls"] <= NO_REGRESSION["pt_heptamer_median"]
                and isl.get("passed") == NO_REGRESSION["pt_island_cells"]
                and isl.get("median_calls") is not None
                and isl["median_calls"] <= NO_REGRESSION["pt_island_median"]
            ),
        }

    for strong_dir in sorted(args.records.glob("strong-*")):
        if strong_dir.is_dir():
            summary["strong_scaling"] = parse_strong_dir(strong_dir)

    text = json.dumps(summary, indent=2) + "\n"
    if args.out_json:
        args.out_json.parent.mkdir(parents=True, exist_ok=True)
        args.out_json.write_text(text, encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
