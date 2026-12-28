#!/usr/bin/env python3
"""Run the string panel's GPRidge search through optbench run."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from h2h.optbench_pin import PIN, checkout_path, load_pin, prepare, run_command, run_env  # noqa: E402

PANELS = {
    "baker": "baker-chan",
    "birkholz": "birkholz-schlegel",
}
SEEDS = (1, 2, 3, 4, 5, 6)


def panel_of(system: str) -> tuple[str, str]:
    kind, _, label = system.partition("/")
    if kind not in PANELS or not label:
        raise ValueError(f"{system} is not a Baker-Chan or Birkholz-Schlegel system")
    return PANELS[kind], label


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="GPRidge string-panel cell through optbench run.")
    parser.add_argument("--cases", type=Path, required=True)
    parser.add_argument("--system", required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--model-root", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.seed not in SEEDS:
        raise SystemExit(f"seed {args.seed} is not one of {list(SEEDS)}")
    panel, label = panel_of(args.system)
    pin = load_pin(PIN)
    where = prepare(checkout_path(), pin)
    args.work.mkdir(parents=True, exist_ok=True)
    output = args.work / "benchmark.dat"
    command = run_command(
        where, pin, "gpridge", panel, output, args.work / "optbench", reaction=label, seed=args.seed
    )
    subprocess.run(command, check=True, env=run_env(where, pin), cwd=str(where))
    starts = output.with_suffix(".starts.jsonl").read_text(encoding="utf-8").splitlines()
    if len(starts) != 1:
        raise RuntimeError(f"optbench run wrote {len(starts)} starts")
    start = json.loads(starts[0])
    record = {
        "system": args.system,
        "set": panel,
        "label": label,
        "method": "gpridge",
        "code": start["code"],
        "version": start["code_version"],
        "seed": args.seed,
        "backend": "uma",
        "solved": bool(start["success"]),
        "wall_s": start["wall_s"],
        "force_calls": start["force_calls"],
        "optbench_template": start["template"],
        "optbench_output": str(output),
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
