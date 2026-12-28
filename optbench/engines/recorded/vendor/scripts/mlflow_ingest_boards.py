#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "mlflow>=2.16",
# ]
# ///
"""Ingest native campaign boards into an MLflow tracking store.

One MLflow run per board (the launch record: runtime, manifest, params
hashes, job) with a nested run per finished cell (the result.json:
calls, walls, validation, identity), and optionally the band log's
per-outer timers as step metrics. Ingestion is idempotent: a board or a
cell already present under the same board directory and cell label is
left alone unless --replace is given.
"""
import argparse
import glob
import hashlib
import json
import os
import re
import statistics
import sys

import mlflow

PT_LINE = re.compile(r"^\[gp_oie\] outer=(\d+) .*?ci_true_Fmax=([0-9.e+-]+).*?"
                     r"pt_inner=([0-9.e+-]+) pt_refit=([0-9.e+-]+).*?"
                     r"pt_fac=([0-9.e+-]+) nobj=(\d+)")


def flat(prefix, value, out):
    if isinstance(value, dict):
        for key, item in value.items():
            flat(f"{prefix}{key}." if prefix else f"{key}.", item, out) if isinstance(item, dict) \
                else out.__setitem__(f"{prefix}{key}", item)
    return out


def scalar_params(settings):
    return {k: str(v) for k, v in settings.items()
            if isinstance(v, (int, float, str, bool)) and v is not None}


def cell_metrics(record):
    metrics = {}
    def put(name, value):
        if isinstance(value, bool):
            metrics[name] = float(value)
        elif isinstance(value, (int, float)) and value is not None:
            metrics[name] = float(value)
    put("passed", record.get("passed"))
    put("converged", record.get("converged"))
    for key in ("search_calls", "search_wall_s", "validation_calls",
                "total_oracle_calls", "pipeline_wall_s", "reference_calls"):
        put(key, record.get(key))
    band = record.get("band") or {}
    for key in ("calls", "wall_s", "validation_wall_s", "peak"):
        put(f"band.{key}", band.get(key))
    put("band.index_escape_dimer_used", band.get("index_escape_dimer_used"))
    dimer = record.get("dimer") or {}
    for key in ("calls", "wall_s", "phases"):
        put(f"dimer.{key}", dimer.get(key))
    validation = record.get("validation") or {}
    for key in ("max_force_eV_per_A", "force_l2_eV_per_A", "n_imaginary",
                "n_imaginary_above_frequency_tolerance", "n_soft_vibrational_modes",
                "n_unresolved_vibrational_modes", "energy_eV"):
        put(f"validation.{key}", validation.get(key))
    put("validation.is_first_order_saddle", validation.get("is_first_order_saddle"))
    identity = record.get("identity") or {}
    put("identity.delta_eV", identity.get("delta_eV"))
    put("identity.reference_energy_eV", identity.get("reference_energy_eV"))
    return metrics


def outer_series(log_path):
    series = []
    with open(log_path, errors="replace") as handle:
        for line in handle:
            match = PT_LINE.match(line)
            if match:
                outer, force, inner, refit, fac, nobj = match.groups()
                series.append((int(outer), float(force), float(inner),
                               float(refit), float(fac), int(nobj)))
    return series


def existing_runs(experiment_id, board_key, cell=None):
    clauses = [f"tags.board_key = '{board_key}'"]
    clauses.append(f"tags.cell = '{cell}'" if cell else "tags.cell = ''")
    return mlflow.search_runs([experiment_id], filter_string=" and ".join(clauses),
                              output_format="list")


def ingest_board(board, experiment_id, replace, with_logs):
    board = os.path.abspath(board.rstrip("/"))
    name = os.path.basename(board)
    launches = sorted(glob.glob(os.path.join(board, "launch-*.json")))
    campaign_path = os.path.join(board, "campaign.json")
    if not launches or not os.path.exists(campaign_path):
        print(f"skip {name}: no launch record", file=sys.stderr)
        return
    launch = json.load(open(launches[-1]))
    campaign = json.load(open(campaign_path))
    board_key = hashlib.sha256(board.encode()).hexdigest()[:16]
    for run in existing_runs(experiment_id, board_key):
        if replace:
            mlflow.delete_run(run.info.run_id)
        else:
            print(f"present {name}")
            return
    settings = {k: v for k, v in campaign.items() if k != "cells"}
    results = sorted(glob.glob(os.path.join(board, "*", "*", "result.json")))
    records = []
    for path in results:
        record = json.load(open(path))
        if record.get("status") != "finished":
            continue
        records.append((os.path.basename(os.path.dirname(path)), path, record))
    with mlflow.start_run(run_name=name, experiment_id=experiment_id) as parent:
        mlflow.set_tags({"board_key": board_key, "board": name, "cell": "",
                         "set": launch.get("set", ""), "job": str(launch.get("job", "")),
                         "source_revision": launch.get("source_revision", ""),
                         "runtime_sha256": launch.get("runtime_sha256", ""),
                         "manifest_sha256": launch.get("manifest_sha256", ""),
                         "params_sha256": launch.get("params_sha256", ""),
                         "submitted_utc": launch.get("submitted_utc", "")})
        mlflow.log_params(scalar_params(settings))
        mlflow.log_param("cpu_slots_per_rank", launch.get("cpu_slots_per_rank"))
        mlflow.log_artifact(launches[-1])
        mlflow.log_artifact(campaign_path)
        passed = [r for _, _, r in records if r.get("passed")]
        calls = [r["search_calls"] for r in passed if r.get("search_calls") is not None]
        walls = [r["search_wall_s"] for r in passed if r.get("search_wall_s") is not None]
        mlflow.log_metrics({
            "cells_finished": len(records), "cells_passed": len(passed),
            "cells_total": len(campaign.get("cells", [])) or len(results),
            "calls_median": statistics.median(calls) if calls else 0.0,
            "calls_mean": statistics.mean(calls) if calls else 0.0,
            "calls_max": max(calls) if calls else 0.0,
            "wall_max_s": max(walls) if walls else 0.0,
        })
        for cell, path, record in records:
            with mlflow.start_run(run_name=cell, experiment_id=experiment_id, nested=True):
                mlflow.set_tags({"board_key": board_key, "board": name, "cell": cell,
                                 "set": record.get("case", {}).get("set", ""),
                                 "source_revision": launch.get("source_revision", ""),
                                 "runtime_sha256": launch.get("runtime_sha256", ""),
                                 "method": record.get("method", ""),
                                 "acceptance_rule": record.get("acceptance_rule", "")})
                mlflow.log_params(scalar_params(record.get("settings") or settings))
                mlflow.log_param("model", record.get("case", {}).get("model", ""))
                mlflow.log_metrics(cell_metrics(record))
                mlflow.log_artifact(path)
                if with_logs:
                    log_path = os.path.join(os.path.dirname(path), "band", "gprn.log")
                    if os.path.exists(log_path):
                        for outer, force, inner, refit, fac, nobj in outer_series(log_path):
                            mlflow.log_metrics({"outer.ci_true_Fmax": force,
                                                "outer.pt_inner_s": inner,
                                                "outer.pt_refit_s": refit,
                                                "outer.pt_fac_s": fac,
                                                "outer.nobj": nobj}, step=outer)
        print(f"ingested {name}: {len(passed)}/{len(records)} passed of {len(results)} cells")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("boards", nargs="+", help="board directories (results/elja-native-*)")
    parser.add_argument("--tracking-uri", default=None,
                        help="MLflow tracking URI (default: sqlite store under mlruns/)")
    parser.add_argument("--experiment", default="native-boards")
    parser.add_argument("--replace", action="store_true", help="re-ingest boards already present")
    parser.add_argument("--logs", action="store_true", help="log per-outer band timers as step metrics")
    args = parser.parse_args()
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    uri = args.tracking_uri or f"sqlite:///{os.path.join(root, 'mlruns', 'gpr_optim.db')}"
    if uri.startswith("sqlite:///"):
        os.makedirs(os.path.dirname(uri[len("sqlite:///"):]), exist_ok=True)
    mlflow.set_tracking_uri(uri)
    experiment = mlflow.get_experiment_by_name(args.experiment)
    experiment_id = experiment.experiment_id if experiment else mlflow.create_experiment(args.experiment)
    for board in args.boards:
        ingest_board(board, experiment_id, args.replace, args.logs)


if __name__ == "__main__":
    main()
