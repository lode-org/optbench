# /// script
# requires-python = ">=3.11"
# dependencies = ["matplotlib", "numpy"]
# ///
#!/usr/bin/env python3
"""Figures and tables for the UMA campaigns.

Two claims are being priced, so two views:

  cost      -- force calls per cell, method against method. The
               distribution matters more than the mean: a method that
               is cheap on easy cells and unbounded on hard ones is
               not cheap.
  agreement -- barrier against the reference barrier for the cells
               both methods finished, so a cost win cannot come from
               converging somewhere else.

Cells that did not finish are drawn as well, at the top of the cost
axis with an open marker, and every panel states how many cells it
averages over. A table that silently drops them reports the wrong
median.
"""

import argparse
import csv
import json
import math
import statistics
from pathlib import Path

TEAL = "#004D40"
CORAL = "#FF655D"
SLATE = "#5B6B73"


def load_rows(csv_path):
    with open(csv_path) as fh:
        return list(csv.DictReader(fh))


def as_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def as_int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def truthy(value):
    return str(value).strip().lower() in ("true", "1", "yes")


def summarize(rows, arms):
    out = {}
    for arm in arms:
        arm_rows = [r for r in rows if r.get("arm") == arm]
        finished = [r for r in arm_rows if truthy(r.get("ok"))]
        converged = [r for r in finished if truthy(r.get("converged"))]
        calls = [as_int(r.get("calls")) for r in converged]
        calls = [c for c in calls if c is not None]
        wall = [as_float(r.get("wall_s")) for r in converged]
        wall = [w for w in wall if w is not None]
        out[arm] = {
            "cells": len(arm_rows),
            "finished": len(finished),
            "converged": len(converged),
            "median_calls": statistics.median(calls) if calls else None,
            "mean_calls": round(statistics.fmean(calls), 1) if calls else None,
            "median_wall_s": round(statistics.median(wall), 1) if wall else None,
            "counted_over": len(calls),
        }
    return out


def plot_cost(rows, arms, out_path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {arms[0]: TEAL}
    if len(arms) > 1:
        colors[arms[1]] = CORAL
    for arm in arms[2:]:
        colors[arm] = SLATE

    fig, ax = plt.subplots(figsize=(5.37, 3.37))
    finished_calls = [
        as_int(r.get("calls"))
        for r in rows
        if truthy(r.get("ok")) and as_int(r.get("calls")) is not None
    ]
    ceiling = max(finished_calls) * 1.15 if finished_calls else 1.0

    for offset, arm in enumerate(arms):
        arm_rows = sorted(
            (r for r in rows if r.get("arm") == arm),
            key=lambda r: r.get("label") or "",
        )
        xs, ys, dnf_x, dnf_y = [], [], [], []
        for index, row in enumerate(arm_rows):
            calls = as_int(row.get("calls"))
            if truthy(row.get("ok")) and calls is not None:
                xs.append(index)
                ys.append(calls)
            else:
                dnf_x.append(index)
                dnf_y.append(ceiling)
        ax.plot(xs, ys, "o", color=colors[arm], label=arm, markersize=4.5,
                alpha=0.9)
        if dnf_x:
            ax.plot(dnf_x, dnf_y, "o", markerfacecolor="none",
                    markeredgecolor=colors[arm], markersize=6,
                    label=f"{arm} did not finish")

    ax.set_xlabel("cell")
    ax.set_ylabel("true force calls")
    ax.set_yscale("log")
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_agreement(rows, arms, out_path, key="forward_barrier_eV"):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if len(arms) < 2:
        return False
    by_label = {}
    for row in rows:
        if not truthy(row.get("ok")):
            continue
        value = as_float(row.get(key))
        if value is None:
            continue
        by_label.setdefault(row.get("label"), {})[row.get("arm")] = value

    pairs = [
        (values[arms[0]], values[arms[1]])
        for values in by_label.values()
        if arms[0] in values and arms[1] in values
    ]
    if not pairs:
        return False

    fig, ax = plt.subplots(figsize=(3.6, 3.4))
    ax.plot([p[0] for p in pairs], [p[1] for p in pairs], "o",
            color=TEAL, markersize=4.5)
    lo = min(min(p) for p in pairs)
    hi = max(max(p) for p in pairs)
    ax.plot([lo, hi], [lo, hi], "-", color=SLATE, linewidth=0.8)
    ax.set_xlabel(f"{arms[0]} barrier (eV)")
    ax.set_ylabel(f"{arms[1]} barrier (eV)")
    worst = max(abs(a - b) for a, b in pairs)
    ax.set_title(f"n = {len(pairs)}, max |diff| = {worst:.3f} eV", fontsize=9)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    return True


def write_table(summary, out_path):
    lines = [
        "| arm | converged / cells | median calls | mean calls | "
        "median wall (s) | counted over |",
        "|---|---|---|---|---|---|",
    ]
    for arm, data in sorted(summary.items()):
        lines.append(
            "| {arm} | {conv}/{cells} | {med} | {mean} | {wall} | {n} |".format(
                arm=arm,
                conv=data["converged"],
                cells=data["cells"],
                med=data["median_calls"],
                mean=data["mean_calls"],
                wall=data["median_wall_s"],
                n=data["counted_over"],
            )
        )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--csv", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--prefix", default="campaign")
    args = ap.parse_args(argv)

    rows = load_rows(args.csv)
    arms = sorted({r.get("arm") for r in rows if r.get("arm")})
    if not arms:
        raise SystemExit(f"no arms in {args.csv}")

    summary = summarize(rows, arms)
    (args.out_dir).mkdir(parents=True, exist_ok=True)
    (args.out_dir / f"{args.prefix}_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n"
    )
    write_table(summary, args.out_dir / f"{args.prefix}_table.md")
    plot_cost(rows, arms, args.out_dir / f"{args.prefix}_cost.png")
    plot_agreement(rows, arms, args.out_dir / f"{args.prefix}_agreement.png")

    for arm, data in sorted(summary.items()):
        print(
            f"{arm}: {data['converged']}/{data['cells']} converged, "
            f"median calls {data['median_calls']} over {data['counted_over']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
