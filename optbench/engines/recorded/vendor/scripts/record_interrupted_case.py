#!/usr/bin/env python3
"""Preserve measured costs for a native case whose scheduler job has stopped."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import re


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cell", type=Path)
    parser.add_argument("--reason", required=True)
    args = parser.parse_args()
    path = args.cell / "result.json"
    record = json.loads(path.read_text())
    if (
        record.get("validation")
        or record.get("passed")
        or (record.get("error") and not record["error"].startswith("Interrupted:"))
    ):
        return
    for key, directory, name in (("band", "band", "gprn"), ("dimer", "saddle", "gprd")):
        log = args.cell / directory / f"{name}.log"
        if not log.is_file():
            continue
        text = log.read_text(errors="replace")
        stage = record.setdefault(key, {})
        complete = re.findall(r"^Oracle calls \(to convergence\):\s*(\d+)", text, re.M)
        if name == "gprd":
            complete = re.findall(
                r"^Final convergence obtained.*total number of image evaluations:\s*(\d+)",
                text,
                re.M,
            )
        partial = re.findall(r"oracle_calls=(\d+)", text)
        stage["calls"] = (
            int(complete[-1]) if complete else max(map(int, partial), default=None)
        )
        stage["calls_complete"] = bool(complete)
        stage["interrupted"] = not bool(complete)
        argv = log.with_suffix(".argv.json")
        if argv.is_file() and "wall_s" not in stage:
            stage["wall_s"] = max(0.0, log.stat().st_mtime - argv.stat().st_mtime)
            stage["wall_s_basis"] = "log timestamps; lower bound"
    stages = [record[key] for key in ("band", "dimer") if key in record]
    calls = [stage.get("calls") for stage in stages]
    known_calls = [n for n in calls if n is not None]
    record["search_calls"] = sum(known_calls) if known_calls else None
    record["search_calls_lower_bound"] = any(
        not stage.get("calls_complete", False) for stage in stages
    )
    record["search_wall_s"] = sum(stage.get("wall_s") or 0.0 for stage in stages)
    record["search_wall_s_lower_bound"] = True
    record["pipeline_wall_s"] = max(
        record.get("pipeline_wall_s") or 0.0,
        record["search_wall_s"]
        + (record.get("validation_run", {}).get("wall_s") or 0.0),
    )
    record["pipeline_wall_s_lower_bound"] = True
    record["status"] = "finished"
    record["error"] = f"Interrupted: {args.reason}"
    record["passed"] = False
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(record, indent=2) + "\n")
    temporary.replace(path)
    print(
        json.dumps(
            {
                "case": args.cell.name,
                "calls": record["search_calls"],
                "lower_bound": record["search_calls_lower_bound"],
            }
        )
    )


if __name__ == "__main__":
    main()
