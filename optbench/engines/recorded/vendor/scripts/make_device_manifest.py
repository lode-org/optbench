#!/usr/bin/env python3
"""Write a board manifest whose cells use packages rebuilt for one device.

usage: make_device_manifest.py --base MANIFEST.json --packages DIR --device cuda \
           --model-dir uma/baker24_cuda --out MANIFEST_cuda.json

DIR holds one rebuild_uma_for_host.py output directory per label
(<label>/result.json with package_sha256 and <label>/<label>.pt2). Every
cell of the base manifest keeps its settings; its model path moves to
<model-dir>/<label>/<label>.pt2 and its sha256 to the rebuilt package's, and
the manifest's oracle_device names the device the packages were traced for.
A label without a successful rebuild stops the script.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, required=True)
    parser.add_argument("--packages", type=Path, required=True)
    parser.add_argument("--model-dir", required=True,
                        help="model path prefix inside the data directory")
    parser.add_argument("--device", default="cuda", choices=("cpu", "cuda"))
    parser.add_argument("--set", help="only the cells of this set")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.base.read_text())
    cells = []
    for cell in manifest["cells"]:
        if args.set and cell["set"] != args.set:
            continue
        label = cell["label"]
        result_path = args.packages / label / "result.json"
        if not result_path.is_file():
            raise FileNotFoundError(f"no rebuild result for {label}: {result_path}")
        result = json.loads(result_path.read_text())
        if result.get("exit_code") != 0 or "package_sha256" not in result:
            raise ValueError(f"rebuild of {label} did not succeed: {result_path}")
        if result.get("device", "cpu") != args.device:
            raise ValueError(f"{label} was traced for {result.get('device')}, not {args.device}")
        rebuilt = dict(cell)
        rebuilt["model"] = f"{args.model_dir}/{label}/{label}.pt2"
        rebuilt["sha256"] = result["package_sha256"]
        # The input checksums are keyed by path: the model's entry moves.
        sums = rebuilt.get("input_sha256")
        if isinstance(sums, dict) and cell["model"] in sums:
            sums = dict(sums)
            del sums[cell["model"]]
            sums[rebuilt["model"]] = result["package_sha256"]
            rebuilt["input_sha256"] = sums
        cells.append(rebuilt)
    if not cells:
        raise ValueError("no cells selected")
    manifest["cells"] = cells
    manifest["oracle_device"] = args.device
    args.out.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"{args.out}: {len(cells)} cells on {args.device}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
