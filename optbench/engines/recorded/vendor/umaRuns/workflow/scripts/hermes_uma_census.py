# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
#!/usr/bin/env python3
"""Composition census over the Hermes/Sella 500.

One AOTI package serves every system that shares a composition and a
spin, so the mint is sized by distinct chemistry rather than by cell
count. On the published set that is 63 packages for 500 systems.

The census is written before any minting so the package list is a
declared input to the campaign rather than a side effect of it.
"""

import argparse
import collections
import json
import zipfile
from pathlib import Path


def formula_of(symbols):
    counts = collections.Counter(symbols)
    return "".join(f"{el}{counts[el]}" for el in sorted(counts))


def read_frame(blob):
    lines = blob.decode().splitlines()
    n_atoms = int(lines[0].strip())
    return [line.split()[0] for line in lines[2 : 2 + n_atoms]]


def census(zip_path):
    archive = zipfile.ZipFile(zip_path)
    names = sorted(n for n in archive.namelist() if n.endswith(".xyz"))
    systems = []
    packages = collections.defaultdict(list)
    for name in names:
        stem = Path(name).stem
        spin_dir = Path(name).parent.name
        spin = 2 if spin_dir.startswith("doublet") else 1
        formula = formula_of(read_frame(archive.read(name)))
        key = (formula, spin)
        label = f"{'doublet' if spin == 2 else 'singlet'}_{stem}"
        systems.append(
            {
                "label": label,
                "spin": spin,
                "charge": 0,
                "formula": formula,
                "package": f"{formula}-s{spin}",
                "source": name,
            }
        )
        packages[key].append(label)
    return {
        "n_systems": len(systems),
        "n_packages": len(packages),
        "systems": systems,
        "packages": [
            {
                "name": f"{formula}-s{spin}",
                "formula": formula,
                "spin": spin,
                "charge": 0,
                "n_systems": len(labels),
                "representative": sorted(labels)[0],
            }
            for (formula, spin), labels in sorted(packages.items())
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--hermes-zip", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)

    result = census(args.hermes_zip)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")
    print(
        f"{result['n_systems']} systems, {result['n_packages']} packages",
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
