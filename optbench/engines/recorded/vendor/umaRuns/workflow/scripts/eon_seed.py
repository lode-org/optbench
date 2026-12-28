"""Birkholz dimer start taken from the retained publication band.

GPRD is started at the seed-band peak with the tangent of that peak.
A Cartesian midpoint of the endpoints is a different geometry. This module
copies the peak and mode out of the publication run named in
``config/publication_c555918f7.json`` and does not recompute the band.

eOn's search point is the loaded displacement, one ``displace_magnitude``
step from ``pos.con`` along ``direction.dat``. ``pos.con`` is therefore the
retained peak shifted back along the retained mode, so the search begins
on the peak. The band's oracle calls stay in ``seed_preparation`` and are
not search calls. A missing or unfinished count stays null.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path


def publication_birkholz_root(repo: Path) -> Path:
    pin = json.loads((repo / "config" / "publication_c555918f7.json").read_text())
    return repo / pin["campaigns"]["birkholz"]


def band_preparation(result: dict) -> dict:
    """Preparation cost recorded on the publication cell. Incomplete stays null."""
    band = result.get("band") or {}
    if band.get("peak") is None:
        raise ValueError("publication run did not retain a seed-band peak")
    calls = band.get("calls")
    complete = (
        band.get("calls_complete") is True
        and isinstance(calls, int)
        and not isinstance(calls, bool)
        and calls >= 0
    )
    return {
        "source": "publication_seed_band",
        "peak": band["peak"],
        "calls": calls if complete else None,
        "calls_complete": complete,
    }


def shift_rows(positions, direction, scale: float):
    """Move each atom back along the unit mode by ``scale``."""
    if len(positions) != len(direction):
        raise ValueError("retained mode does not match the peak")
    shifted = []
    for pos, row in zip(positions, direction):
        shifted.append(tuple(float(pos[i]) - scale * float(row[i]) for i in range(3)))
    return shifted


def _rows(path: Path):
    rows = []
    for line in path.read_text().splitlines():
        if not line.strip():
            continue
        parts = line.split()
        if len(parts) < 3:
            raise ValueError(f"retained mode is short: {path}")
        rows.append(tuple(float(part) for part in parts[:3]))
    if not rows:
        raise ValueError(f"retained mode is empty: {path}")
    return rows


def stage_publication_seed(repo: Path, label: str, reactant: Path, dest: Path,
                           magnitude: float, extract=None,
                           retained_root: Path | None = None) -> dict:
    """Write ``pos.con`` and ``direction.dat`` from the retained publication cell."""
    base = publication_birkholz_root(repo) if retained_root is None else Path(retained_root)
    cell = base / "birkholz" / label
    result_path = cell / "result.json"
    if not result_path.is_file():
        raise ValueError(
            "publication run has no retained Birkholz cell at "
            f"{cell}; a Cartesian midpoint is not that start"
        )
    result = json.loads(result_path.read_text())
    preparation = band_preparation(result)
    seed_dir = dest / "_publication_seed"
    seed_dir.mkdir(parents=True, exist_ok=True)
    if extract is None:
        from run_native_case import band_peak

        def extract(band, template, output):
            recorded = preparation["peak"]
            written = band_peak(band, template, output)
            if written != recorded:
                raise ValueError(
                    f"band log peak {written} differs from retained peak {recorded}"
                )

    extract(cell / "band", reactant, seed_dir)
    direction = _rows(seed_dir / "direction.dat")
    import readcon as rc

    frame = rc.read_first_frame(str(seed_dir / "pos.con"))
    if len(frame.atoms) != len(direction):
        raise ValueError("retained peak atom count differs from the mode")
    shifted = shift_rows(
        [(atom.x, atom.y, atom.z) for atom in frame.atoms], direction, magnitude,
    )
    for atom, (x, y, z) in zip(frame.atoms, shifted):
        atom.x, atom.y, atom.z = x, y, z
    rc.write_con(str(dest / "pos.con"), [frame], precision=17)
    (dest / "direction.dat").write_text((seed_dir / "direction.dat").read_text())
    preparation["cell"] = str(cell)
    preparation["result"] = str(result_path)
    preparation["source_sha256"] = {}
    for source in (result_path, cell / "band/band.h5", cell / "band/gprn.log"):
        with source.open("rb") as stream:
            preparation["source_sha256"][str(source.relative_to(cell))] = (
                hashlib.file_digest(stream, "sha256").hexdigest()
            )
    return preparation
