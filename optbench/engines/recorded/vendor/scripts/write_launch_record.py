#!/usr/bin/env python3
"""Write launch-snakemake.json for a board that already has a plan.json.

usage: write_launch_record.py BOARD_DIRECTORY [--exclusive]

Boards prepared before the launch record was written lack it, and the
force-convergence summary, the publication packager and the MLflow ingest
all read launch-*.json. The record is derived from plan.json alone; its
timestamp is the plan's modification time.
"""

import argparse
import importlib.util
import json
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("launch_native_campaign", HERE / "launch_native_campaign.py")
launcher = importlib.util.module_from_spec(spec)
spec.loader.exec_module(launcher)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("board", type=Path)
    parser.add_argument("--exclusive", action="store_true")
    args = parser.parse_args()
    plan_path = args.board / "plan.json"
    plan = json.loads(plan_path.read_text())
    stamp = datetime.fromtimestamp(plan_path.stat().st_mtime, timezone.utc).isoformat()
    record = launcher.launch_record(plan, args.exclusive, stamp)
    (args.board / "launch-snakemake.json").write_text(json.dumps(record, indent=2) + "\n")
    print(args.board / "launch-snakemake.json")


if __name__ == "__main__":
    main()
