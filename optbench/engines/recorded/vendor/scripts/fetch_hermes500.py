#!/usr/bin/env python3
"""Fetch the Hermes 500 saddle-guess geometries.

The set is the supporting information of Hermes, Sargsyan, Najm and Zádor,
J. Chem. Theory Comput. 2022, 18, 6974–6988
(doi:10.1021/acs.jctc.2c00395): 500 initial structures that approximate
saddle points (265 singlets, 000–264; 235 doublets, 000–234) and the
example Sella/NWChem script ``calc.py``. Yuan et al., Nat. Commun. 2024,
used the 240 closed-shell reactions left after dropping the 25 singlets
that also sit in Transition1x. Goswami et al., J. Chem. Theory Comput.
2025, ran the full 500 against Sella.

The ACS supplement itself is the canonical file. From this environment
that host answers with a challenge page, so the default download is the
public copy of the same archive committed in
TheochemUI/gpr_sella_repro (``data/sella_si_data.zip``), which is the
archive the existing Hermes UMA campaign reads. Pass ``--url`` for
another copy, including a file from a Hugging Face dataset.

Extracted structures are campaign data and stay out of git. They belong
on a Hugging Face dataset under HaoZeke (``HaoZeke/hermes500``). This
script does not create that dataset.
"""
from __future__ import annotations

import argparse
import io
import os
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_URL = (
    "https://github.com/TheochemUI/gpr_sella_repro/raw/main/data/sella_si_data.zip"
)
PAPER = "https://doi.org/10.1021/acs.jctc.2c00395"
HF_DATASET = "https://huggingface.co/datasets/HaoZeke/hermes500"


def _download(url: str) -> bytes:
    request = urllib.request.Request(url, headers={"User-Agent": "gpridge-repro-fetch"})
    with urllib.request.urlopen(request, timeout=120) as response:
        payload = response.read()
    if payload[:2] != b"PK":
        raise ValueError(f"{url} did not return a zip archive")
    return payload


def _members(archive: zipfile.ZipFile) -> list[str]:
    return [name for name in archive.namelist() if name.endswith(".xyz")]


def _check(archive: zipfile.ZipFile) -> dict[str, int]:
    names = _members(archive)
    counts = {"singlets": 0, "doublets": 0}
    for name in names:
        parent = Path(name).parent.name
        if parent not in counts:
            raise ValueError(f"unexpected geometry path: {name}")
        counts[parent] += 1
    if counts != {"singlets": 265, "doublets": 235}:
        raise ValueError(f"expected 265 singlets and 235 doublets, found {counts}")
    scripts = [name for name in archive.namelist() if name.endswith("calc.py")]
    if len(scripts) != 1:
        raise ValueError("the archive is missing the SI calc.py script")
    text = archive.read(scripts[0]).decode()
    if "basis='3-21G'" not in text.replace(" ", "") and "basis='3-21G'" not in text:
        if "3-21G" not in text or "Sella" not in text:
            raise ValueError("calc.py is not the Sella HF/3-21G SI script")
    return {"singlets": 265, "doublets": 235, "xyz": len(names)}


def extract(payload: bytes, dest: Path) -> dict[str, int]:
    dest.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        counts = _check(archive)
        for name in _members(archive):
            parent = Path(name).parent.name
            target = dest / parent / Path(name).name
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(archive.read(name))
    return counts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--url", default=os.environ.get("HERMES500_URL", DEFAULT_URL))
    parser.add_argument("--dest", type=Path, default=ROOT / "data" / "hermes500")
    args = parser.parse_args()
    payload = _download(args.url)
    counts = extract(payload, args.dest)
    print(
        f"{counts['xyz']} geometries ({counts['singlets']} singlets, "
        f"{counts['doublets']} doublets) -> {args.dest}"
    )
    print(f"paper: {PAPER}")
    print(f"dataset (not created here): {HF_DATASET}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
