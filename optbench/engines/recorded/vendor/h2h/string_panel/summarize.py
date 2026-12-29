#!/usr/bin/env python3
"""Build results.csv and SUMMARY.md from the seeded same-host runs."""
from __future__ import annotations

import os

import csv
import json
from pathlib import Path

import numpy as np

OUT: Path | None = None
TABLE: Path | None = None
SUMMARY: Path | None = None
MISS: Path | None = None
CASES: list | None = None
PANEL_CASES = "/src/panel/cases.json"
METHODS = ("mlfsm", "fsm", "pygsm-de", "pygsm-se", "gpridge")
STRINGS = ("mlfsm", "fsm", "pygsm-de", "pygsm-se")
COLUMNS = [
    "system", "method", "code", "version", "seed", "converged",
    "force_calls", "wall_s", "saddle_energy", "delta_E_vs_panel", "n_imag", "error",
    "growth_calls", "refinement_calls", "validation_calls", "search_wall_s",
    "rmsd_A", "fmax_achieved", "wall_with_model_load_s", "wall_without_model_load_s",
    "model_load_s", "omp_num_threads", "harness_fault",
]


def percentile(values, q):
    return float(np.percentile(np.asarray(values, dtype=float), q, method="linear"))


def median_iqr(values):
    if not values:
        return None, None
    med = float(np.median(np.asarray(values, dtype=float)))
    iqr = percentile(values, 75) - percentile(values, 25)
    return med, iqr


def _path(given: Path | None, name: str) -> Path:
    if given is not None:
        return given
    raw = os.environ.get(name)
    if not raw:
        raise RuntimeError(f"{name} is unset")
    return Path(raw)


def _cases() -> list:
    if CASES is not None:
        return CASES
    path = Path(os.environ.get("H2H_CASES") or PANEL_CASES)
    return json.loads(path.read_text())


def load_rows():
    out = _path(OUT, "H2H_OUT")
    rows = []
    if not out.exists():
        return rows
    for path in sorted(out.rglob("s*.json")):
        try:
            row = json.loads(path.read_text())
        except json.JSONDecodeError:
            continue
        rows.append(row)
    return rows


def counted(rows):
    return [row for row in rows if not row.get("harness_fault")]


def fmt(med, iqr):
    if med is None:
        return "n/a"
    return f"{med:.3g} ({iqr:.3g})"


def num(value):
    return "n/a" if value is None else f"{value:.3g}"


def main():
    table = _path(TABLE, "H2H_TABLE")
    summary = _path(SUMMARY, "H2H_SUMMARY")
    miss = _path(MISS, "H2H_MISS")
    cases = _cases()
    rows = load_rows()
    with table.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: row.get(key) for key in COLUMNS})

    gpridge = {(row["system"], row["seed"]): row for row in counted(rows) if row.get("method") == "gpridge"}
    lines = ["# String methods against gpridge 0.5.0 on this host", ""]
    lines.append(
        "Endpoints are the published geometries. The six repeats are wall-time samples of the same command. "
        "gpridge builds its own initial band with --idpp --sidpp --sidpp-geodesic, seed 42, linalg-threads 2. "
        "ML-FSM grows with RIC, the freezing string with LST, and pyGSM with DLC. "
        "Jobs run one at a time on this host. "
        "force_calls excludes the frequency check. "
        "wall_without_model_load_s excludes model load and, for gpridge, excludes the second load used only for that check. "
        "A pass is the published saddle certificate: fmax <= 0.0514221 eV/A, one imaginary mode, and no unresolved mode after the 0.01 A stencil and its refinement. Connectivity is pending and is not part of the pass. "
        "A UMA engine fault is a harness fault and is left out of the success ratio. "
        "Medians and IQRs use Hyndman-Fan type 7 over converged runs."
    )
    lines.append("")
    lines.append("| method | success | median calls (IQR) | median wall without load s (IQR) | median wall with load s (IQR) | gpridge median calls | gpridge median wall without load s |")
    lines.append("| --- | --- | --- | --- | --- | --- | --- |")
    for method in STRINGS:
        subset = counted([row for row in rows if row.get("method") == method])
        ok = [row for row in subset if row.get("converged") is True]
        calls = [row["force_calls"] for row in ok if row.get("force_calls") is not None]
        walls = [row["wall_without_model_load_s"] for row in ok if row.get("wall_without_model_load_s") is not None]
        loaded = [row["wall_with_model_load_s"] for row in ok if row.get("wall_with_model_load_s") is not None]
        matched = []
        for row in ok:
            other = gpridge.get((row.get("system"), row.get("seed")))
            if other and other.get("converged") is True and other.get("force_calls") is not None:
                matched.append(other)
        g_calls = [row["force_calls"] for row in matched]
        g_wall = [row["wall_without_model_load_s"] for row in matched if row.get("wall_without_model_load_s") is not None]
        c_med, c_iqr = median_iqr(calls)
        w_med, w_iqr = median_iqr(walls)
        l_med, l_iqr = median_iqr(loaded)
        g_med, _ = median_iqr(g_calls)
        gw_med, _ = median_iqr(g_wall)
        lines.append(
            f"| {method} | {len(ok)}/{len(subset)} | {fmt(c_med, c_iqr)} | {fmt(w_med, w_iqr)} | {fmt(l_med, l_iqr)} | {num(g_med)} | {num(gw_med)} |"
        )
    g_subset = counted([row for row in rows if row.get("method") == "gpridge"])
    g_ok = [row for row in g_subset if row.get("converged") is True]
    g_calls = [row["force_calls"] for row in g_ok if row.get("force_calls") is not None]
    g_walls = [row["wall_without_model_load_s"] for row in g_ok if row.get("wall_without_model_load_s") is not None]
    g_loaded = [row["wall_with_model_load_s"] for row in g_ok if row.get("wall_with_model_load_s") is not None]
    c_med, c_iqr = median_iqr(g_calls)
    w_med, w_iqr = median_iqr(g_walls)
    l_med, l_iqr = median_iqr(g_loaded)
    lines.append(
        f"| gpridge | {len(g_ok)}/{len(g_subset)} | {fmt(c_med, c_iqr)} | {fmt(w_med, w_iqr)} | {fmt(l_med, l_iqr)} | {num(c_med)} | {num(w_med)} |"
    )
    lines.append("")
    lines.append("## Growth and refinement")
    lines.append("")
    lines.append("| method | median growth | median refinement | median sum |")
    lines.append("| --- | --- | --- | --- |")
    for method in METHODS:
        ok = [row for row in counted(rows) if row.get("method") == method and row.get("converged") is True]
        growth, _ = median_iqr([row["growth_calls"] for row in ok if row.get("growth_calls") is not None])
        refine, _ = median_iqr([row["refinement_calls"] for row in ok if row.get("refinement_calls") is not None])
        total, _ = median_iqr([row["force_calls"] for row in ok if row.get("force_calls") is not None])
        lines.append(f"| {method} | {num(growth)} | {num(refine)} | {num(total)} |")
    lines.append("")
    lines.append("## Coverage")
    lines.append("")
    attempted = {(row.get("method"), row.get("system"), row.get("seed")) for row in rows}
    expected = {
        (method, case["system"], seed)
        for method in METHODS
        for case in cases
        for seed in range(6)
    }
    missing = sorted(expected - attempted)
    if missing:
        lines.append(f"{len(missing)} scheduled runs have no result record.")
        for item in missing:
            lines.append(f"- {item[1]} {item[0]} seed {item[2]}")
    else:
        lines.append("Every scheduled system, method, and seed has a result record.")
    faults = [row for row in rows if row.get("harness_fault")]
    lines.append("")
    lines.append(f"{len(faults)} runs are harness faults and are excluded from the success ratios above.")
    crashes = [row for row in counted(rows) if row.get("traceback")]
    if crashes:
        lines.append("")
        lines.append(f"{len(crashes)} method runs raised an exception. The error column of results.csv has the message.")
        kinds = {}
        for row in crashes:
            key = (row.get("error") or "").split(":", 1)[0]
            kinds[key] = kinds.get(key, 0) + 1
        for key, count in sorted(kinds.items(), key=lambda item: -item[1]):
            lines.append(f"- {count} {key}")
    lines.append("")
    lines.append(
        "Settings. Endpoints are the published panel geometries, with no added displacement. "
        "ML-FSM places nodes with RIC, keeps 9 nodes, 1 L-BFGS-B step, 3 line searches, and a 0.3 A bound, then geomeTRIC RS-P-RFO. "
        "The freezing string method places nodes with LST, keeps 18 nodes, 2 L-BFGS-B steps, and the same bound and refinement. "
        "pyGSM double-ended uses 11 nodes, DLC interpolation, 3 growth steps, and climb only, matching the ASE example. "
        "pyGSM single-ended uses 20 nodes, DLC, 20 growth steps, driving coordinates from pyGSM's topology, and find-and-climb. "
        "gpridge builds its own initial band inside gprn with --idpp true --sidpp true --sidpp-geodesic true, "
        "seed 42, linalg-threads 2, kernel-threads 1. Baker is the band only. Birkholz is that band then gprd "
        "with params.bin from paper_c555918f7.toml. "
        "A pass uses that same 0.01 A stencil and rgsaddle GS2 IRC. "
        "pyGSM double-ended follows the ASE example: 11 nodes, 3 growth steps, 100 iterations, TRIC, climb only (rtype 1). "
        "A saddle more than 1e-3 eV from the panel saddle that still passes is a distinct valid saddle."
    )
    lines.append("")
    lines.append("## Failures")
    lines.append("")
    failed = [row for row in rows if row.get("converged") is not True]
    if not failed:
        lines.append("No failures.")
    else:
        lines.append(f"{len(failed)} runs did not converge. Each cause is the error recorded by that run.")
        for row in sorted(failed, key=lambda item: (str(item.get("method")), str(item.get("system")), item.get("seed") or 0)):
            cause = (row.get("error") or "no error recorded").replace("\n", " ")
            lines.append(f"- {row.get('method')} {row.get('system')} seed {row.get('seed')}: {cause}")
    lines.append("")
    lines.append("## Raw samples")
    lines.append("")
    lines.append("Force calls and wall times of passing runs, printed as %.17g.")
    for method in METHODS:
        good = [row for row in counted(rows) if row.get("method") == method and row.get("converged") is True]
        calls = " ".join(f"{row['force_calls']:.17g}" for row in good if isinstance(row.get("force_calls"), (int, float)))
        walls = " ".join(f"{row['wall_without_model_load_s']:.17g}" for row in good if isinstance(row.get("wall_without_model_load_s"), (int, float)))
        lines.append(f"{method} force_calls {calls}")
        lines.append(f"{method} wall_without_model_load_s {walls}")
    if miss.exists():
        lines.append("")
        lines.append("## v4 gpridge misses, root cause")
        lines.append("")
        lines.append("| cell | seed | kind | cause |")
        lines.append("| --- | --- | --- | --- |")
        for line in miss.read_text().splitlines()[1:]:
            parts = line.split("\t")
            cell, seed, kind, cause = parts[0], parts[1], parts[2], parts[-1]
            lines.append(f"| {cell} | {seed} | {kind} | {cause} |")
    lines.append("")
    summary.write_text("\n".join(lines) + "\n")
    print(f"rows {len(rows)} csv {table}")


if __name__ == "__main__":
    main()
