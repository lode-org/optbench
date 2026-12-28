#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "mlflow>=2.16",
# ]
# ///
"""Ingest public GP baseline cell JSON into an MLflow tracking store.

Native rg-lbfgs / gprn boards use mlflow_ingest_boards.py (experiment
native-boards). This script is the other half: one parent run per
engine/arm, a nested run per cell. Default walk:

  umaRuns/provenance/dtu_mlneb
  umaRuns/provenance/dtu_mlneb_maxstep05
  umaRuns/provenance/gpr_calculator

plus any umaRuns/results/baselines/*/*.json not already represented
under the same (arm, label). Provenance wins when both exist.

Tags: engine, label, ok. Metrics: ok, calls, wall_used_s, fmax (only
values present in the JSON; nothing is invented). The cell JSON is
logged as an artifact. Idempotent unless --replace. Default store:
sqlite:///mlruns/gpr_optim.db, experiment public-gp-baselines.
"""
from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
import sys

import mlflow

DEFAULT_ARMS = (
    "umaRuns/provenance/dtu_mlneb",
    "umaRuns/provenance/dtu_mlneb_maxstep05",
    "umaRuns/provenance/gpr_calculator",
    "umaRuns/provenance/dlfind_gprts",
    "umaRuns/provenance/gprd_am1_residual",
)
RESULTS_GLOB = "umaRuns/results/baselines/*/*.json"


def cell_metrics(record: dict) -> dict:
    out = {}

    def put(name, value):
        if isinstance(value, bool):
            out[name] = float(value)
        elif isinstance(value, (int, float)) and value is not None:
            out[name] = float(value)

    put("ok", record.get("ok"))
    put("calls", record.get("calls"))
    put("wall_used_s", record.get("wall_used_s"))
    put("fmax", record.get("fmax"))
    return out


def existing(experiment_id, board_key, cell=None):
    clauses = [f"tags.board_key = '{board_key}'"]
    clauses.append(f"tags.cell = '{cell}'" if cell else "tags.cell = ''")
    return mlflow.search_runs(
        [experiment_id], filter_string=" and ".join(clauses), output_format="list"
    )


def load_cell(path: str):
    record = json.load(open(path))
    if not isinstance(record, dict):
        return None
    label = record.get("label") or os.path.splitext(os.path.basename(path))[0]
    arm = os.path.basename(os.path.dirname(os.path.abspath(path)))
    engine = record.get("engine") or arm
    return engine, arm, label, path, record


def collect(root: str, arms: list[str]) -> dict:
    """Group cells by (engine, arm). First path for a (arm, label) wins."""
    groups = {}
    seen = set()

    def add(path: str) -> None:
        loaded = load_cell(path)
        if loaded is None:
            print(f"skip {path}: not a cell object", file=sys.stderr)
            return
        engine, arm, label, path, record = loaded
        key = (arm, label)
        if key in seen:
            return
        seen.add(key)
        groups.setdefault((engine, arm), []).append((label, path, record))

    for arm_dir in arms:
        arm_dir = os.path.abspath(arm_dir.rstrip("/"))
        if not os.path.isdir(arm_dir):
            print(f"skip {arm_dir}: not a directory", file=sys.stderr)
            continue
        cells = sorted(
            p
            for p in os.listdir(arm_dir)
            if p.endswith(".json") and p != "manifest.json"
        )
        if not cells:
            print(f"skip {os.path.basename(arm_dir)}: no cell JSON", file=sys.stderr)
            continue
        for fname in cells:
            add(os.path.join(arm_dir, fname))
    for path in sorted(glob.glob(os.path.join(root, RESULTS_GLOB))):
        add(path)
    return groups


def ingest_arm(engine, arm, records, experiment_id, replace):
    board_key = hashlib.sha256(f"{engine}/{arm}".encode()).hexdigest()[:16]
    present = existing(experiment_id, board_key)
    if present and not replace:
        print(f"present {engine}/{arm}")
        return
    if present and replace:
        for run in mlflow.search_runs(
            [experiment_id],
            filter_string=f"tags.board_key = '{board_key}'",
            output_format="list",
        ):
            mlflow.delete_run(run.info.run_id)
    records = sorted(records, key=lambda item: item[0])
    with mlflow.start_run(run_name=f"{engine}/{arm}", experiment_id=experiment_id):
        oks = [r for _, _, r in records if r.get("ok") is True]
        fails = [r for _, _, r in records if r.get("ok") is False]
        parent_ok = bool(records) and all(r.get("ok") is True for _, _, r in records)
        mlflow.set_tags(
            {
                "board_key": board_key,
                "cell": "",
                "engine": str(engine),
                "label": arm,
                "ok": str(parent_ok),
                "arm": arm,
                "kind": "public-gp-baseline",
            }
        )
        mlflow.log_metrics(
            {
                "ok": float(parent_ok),
                "cells": float(len(records)),
                "cells_ok": float(len(oks)),
                "cells_fail": float(len(fails)),
            }
        )
        for label, path, record in records:
            with mlflow.start_run(
                run_name=label, experiment_id=experiment_id, nested=True
            ):
                cell_ok = record.get("ok")
                mlflow.set_tags(
                    {
                        "board_key": board_key,
                        "cell": label,
                        "engine": str(record.get("engine") or engine),
                        "label": str(label),
                        "ok": str(cell_ok),
                        "arm": arm,
                        "kind": "public-gp-baseline",
                    }
                )
                mlflow.log_metrics(cell_metrics(record))
                mlflow.log_artifact(path)
        print(
            f"ingested {engine}/{arm}: {len(oks)} ok / {len(fails)} fail / {len(records)} cells"
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "arms",
        nargs="*",
        help="provenance directories (default: dtu_mlneb, dtu_mlneb_maxstep05, gpr_calculator)",
    )
    parser.add_argument("--tracking-uri", default=None)
    parser.add_argument("--experiment", default="public-gp-baselines")
    parser.add_argument("--replace", action="store_true")
    args = parser.parse_args()
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    uri = args.tracking_uri or f"sqlite:///{os.path.join(root, 'mlruns', 'gpr_optim.db')}"
    if uri.startswith("sqlite:///"):
        os.makedirs(os.path.dirname(uri[len("sqlite:///") :]), exist_ok=True)
    mlflow.set_tracking_uri(uri)
    experiment = mlflow.get_experiment_by_name(args.experiment)
    experiment_id = (
        experiment.experiment_id
        if experiment
        else mlflow.create_experiment(args.experiment)
    )
    arms = args.arms or [os.path.join(root, rel) for rel in DEFAULT_ARMS]
    groups = collect(root, arms)
    for (engine, arm), records in sorted(groups.items()):
        ingest_arm(engine, arm, records, experiment_id, args.replace)


if __name__ == "__main__":
    main()
