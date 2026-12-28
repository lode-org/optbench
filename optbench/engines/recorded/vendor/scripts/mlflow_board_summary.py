#!/usr/bin/env python3
"""Summarize a native board as a parent MLflow run over the cells' own runs.

The binaries write one run per stage of a cell (band, dimer) into the
board's store (``<board>/mlruns``) as they run, and the campaign runner
attaches the validation, identity, and cost of each cell to the run of
its final stage. This script adds the board level: one run per board
carrying the pass count, the call medians, the launch record (runtime,
manifest, job), and a CSV of the cells, and it nests every cell run under
it (``mlflow.parentRunId``) so the UI shows the board as a tree. Re-running
replaces the board run for the same board directory.

    python scripts/mlflow_board_summary.py results/elja-native-<sha>-birkholz ...
    mlflow ui --backend-store-uri file://$PWD/results/elja-native-<sha>-birkholz/mlruns
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import os
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "umaRuns/workflow/scripts"))
from mlflow_track import Run, experiment_id  # noqa: E402


def cell_records(board: Path):
    for result in sorted(board.glob("*/*/result.json")):
        try:
            record = json.loads(result.read_text())
        except json.JSONDecodeError:
            continue
        yield result.parent, record


def cell_run_identity(record):
    for stage in ("dimer", "band"):
        identity = (record.get(stage) or {}).get("mlflow")
        if identity:
            return identity
    return None


def summarize(board: Path, tracking_uri: str, replace: bool):
    store = board / "mlruns"
    if not store.is_dir():
        print(f"{board}: no mlruns store (cells ran without tracking)")
        return None
    experiment_dirs = [d for d in store.iterdir() if d.is_dir() and (d / "meta.yaml").exists()]
    if not experiment_dirs:
        print(f"{board}: empty store")
        return None
    name = None
    for line in (experiment_dirs[0] / "meta.yaml").read_text().splitlines():
        if line.startswith("name: '"):
            name = line[len("name: '"):-1].replace("''", "'")
    name = name or board.name
    # A previous board run for this directory is retired (its
    # lifecycle_stage set to deleted) before the new one is written.
    marker = store / "board_run.json"
    if marker.exists():
        previous = json.loads(marker.read_text())
        meta = Path(previous["run_dir"]) / "meta.yaml"
        if meta.exists():
            if not replace:
                print(f"{board}: board run exists ({previous['run_id']}); use --replace")
                return previous
            meta.write_text(meta.read_text().replace("lifecycle_stage: active",
                                                     "lifecycle_stage: deleted"))
    rows = []
    for cell, record in cell_records(board):
        rows.append({
            "set": record.get("case", {}).get("set"),
            "label": record.get("case", {}).get("label"),
            "status": record.get("status"),
            "passed": record.get("passed"),
            "converged": record.get("converged"),
            "search_calls": record.get("search_calls"),
            "validation_calls": record.get("validation_calls"),
            "total_oracle_calls": record.get("total_oracle_calls"),
            "search_wall_s": record.get("search_wall_s"),
            "pipeline_wall_s": record.get("pipeline_wall_s"),
            "delta_eV": (record.get("identity") or {}).get("delta_eV"),
            "n_imaginary": (record.get("validation") or {}).get("n_imaginary"),
            "error": record.get("error"),
            "run_id": (cell_run_identity(record) or {}).get("run_id"),
            "band_run_id": ((record.get("band") or {}).get("mlflow") or {}).get("run_id"),
            "dimer_run_id": ((record.get("dimer") or {}).get("mlflow") or {}).get("run_id"),
        })
    tags = {"board": board.name, "kind": "board"}
    if os.environ.get("SLURM_JOB_ID"):
        tags["slurm_job"] = os.environ["SLURM_JOB_ID"]
    # The cells' identities name the experiment directory the binaries
    # wrote; the board run joins it.
    cell_experiment_ids = {(cell_run_identity(r) or {}).get("experiment_id")
                           for _, r in cell_records(board)} - {None}
    experiment_dir_id = next(iter(cell_experiment_ids), experiment_dirs[0].name)
    run = Run.create(store, name, f"board {board.name}", tags=tags, tracking_uri=tracking_uri,
                     experiment_id_override=experiment_dir_id)
    launch = board / "launch.json"
    if launch.is_file():
        run.log_artifact(launch)
        try:
            for key, value in json.loads(launch.read_text()).items():
                if isinstance(value, (str, int, float, bool)):
                    run.log_param(f"launch.{key}", value)
        except json.JSONDecodeError:
            pass
    settings = next((r.get("settings") for _, r in cell_records(board) if r.get("settings")), {})
    for key, value in (settings or {}).items():
        if isinstance(value, (str, int, float, bool)):
            run.log_param(key, value)
    finished = [r for r in rows if r["status"] == "finished"]
    passed = [r for r in rows if r["passed"]]
    calls = [r["search_calls"] for r in passed if isinstance(r["search_calls"], (int, float))]
    walls = [r["search_wall_s"] for r in passed if isinstance(r["search_wall_s"], (int, float))]
    run.log_metric("board.cells", len(rows))
    run.log_metric("board.finished", len(finished))
    run.log_metric("board.passed", len(passed))
    run.log_metric("board.running", sum(1 for r in rows if r["status"] == "running"))
    if calls:
        run.log_metric("board.search_calls_median", statistics.median(calls))
        run.log_metric("board.search_calls_mean", statistics.fmean(calls))
        run.log_metric("board.search_calls_max", max(calls))
    if walls:
        run.log_metric("board.search_wall_s_median", statistics.median(walls))
        run.log_metric("board.search_wall_s_max", max(walls))
    for index, row in enumerate(sorted(rows, key=lambda r: str(r["label"]))):
        step = index + 1
        run.log_metric("cell.search_calls", row["search_calls"], step)
        run.log_metric("cell.search_wall_s", row["search_wall_s"], step)
        run.log_metric("cell.passed", bool(row["passed"]), step)
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0].keys()) if rows else ["label"])
    writer.writeheader()
    writer.writerows(rows)
    (run.directory / "artifacts" / "cells.csv").write_text(buffer.getvalue())
    # Nest each cell's stage runs under the board run.
    for row in rows:
        for run_id in (row["band_run_id"], row["dimer_run_id"]):
            if not run_id:
                continue
            tags_dir = store / experiment_dir_id / run_id / "tags"
            if tags_dir.is_dir():
                (tags_dir / "mlflow.parentRunId").write_text(run.run_id)
    run.finish("FINISHED")
    marker.write_text(json.dumps(run.identity(), indent=2) + "\n")
    print(f"{board}: board run {run.run_id}: {len(passed)}/{len(rows)} passed"
          + (f", median search calls {statistics.median(calls):g}" if calls else ""))
    return run.identity()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("boards", nargs="+", type=Path)
    parser.add_argument("--tracking-uri", default=os.environ.get("GPR_MLFLOW_TRACKING_URI", ""))
    parser.add_argument("--replace", action="store_true")
    parser.add_argument("--read-only", action="store_true", help="print cell outcomes without changing tracking records")
    args = parser.parse_args()
    for board in args.boards:
        if args.read_only:
            rows = [{key: record.get(key) for key in
                     ("status", "passed", "search_calls", "total_oracle_calls", "pipeline_wall_s", "error")}
                    | {"label": record["case"]["label"]}
                    for _, record in cell_records(board.resolve())]
            print(json.dumps({"board": board.name, "passed": sum(bool(row["passed"]) for row in rows),
                              "cells": rows}))
            continue
        summarize(board.resolve(), args.tracking_uri, args.replace)


if __name__ == "__main__":
    main()
