#!/usr/bin/env python3
"""Select element or base chemical types through the native environment loader."""
import argparse
import hashlib
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--grouping", choices=("elements", "base"), default="elements")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    manifest = json.loads(args.manifest.read_text())
    manifest["cells"] = [c for c in manifest["cells"] if c["set"] == "birkholz"]
    assert len(manifest["cells"]) == 20
    manifest["pair_environment_types"] = True
    records = []
    for cell in manifest["cells"]:
        source = root / "data" / cell["environment_types"]
        rows = []
        for line in source.read_text().splitlines():
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            fields = [int(value) for value in line.split()]
            if len(fields) not in (3, 4) or any(value < 0 for value in fields):
                raise ValueError(f"invalid atom type row: {source}")
            index, number, label = fields[:3]
            if index != len(rows) or number <= 0 or label < 0:
                raise ValueError(f"invalid atom type row: {source}")
            if args.grouping == "base" and len(fields) != 4:
                raise ValueError(f"base chemical type is missing: {source}")
            selected = number if args.grouping == "elements" else fields[3]
            rows.append((index, number, selected))
        destination = Path("environments") / args.grouping / "birkholz" / cell["label"] / "types.dat"
        target = root / "data" / destination
        target.parent.mkdir(parents=True, exist_ok=True)
        column = "element_type" if args.grouping == "elements" else "environment_type"
        text = f"# atom_index atomic_number {column}\n" + "".join(
            f"{index} {number} {label}\n" for index, number, label in rows)
        if target.exists() and target.read_text() != text:
            raise ValueError(f"type mapping differs: {target}")
        target.write_text(text)
        cell["environment_types"] = str(destination)
        records.append({"label":cell["label"], "source": str(source.relative_to(root)),
                        "source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                        "output": str(target.relative_to(root)),
                        "output_sha256": hashlib.sha256(target.read_bytes()).hexdigest(),
                        "atoms":len(rows), "elements": sorted({r[1] for r in rows}),
                        "types": sorted({r[2] for r in rows})})
    args.output.write_text(json.dumps(manifest, indent=2) + "\n")
    args.output.with_suffix(".types.json").write_text(
        json.dumps({"loader":"loadEnvironmentAtomTypes", "grouping":args.grouping, "records":records}, indent=2) + "\n")
    print(f"{len(records)} explicit {args.grouping} maps written")


if __name__ == "__main__":
    main()
