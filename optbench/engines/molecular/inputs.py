"""Endpoints and traced UMA packages for the molecular problems."""

from __future__ import annotations

import hashlib
import json
import os
import tarfile
import urllib.request
from pathlib import Path

from optbench.engines.molecular.potential import read_con
from optbench.engines.molecular.protocol import DATA

PANELS = {
    "double-ended-saddle-search/baker-chan": "baker",
    "double-ended-saddle-search/birkholz-schlegel": "birkholz",
}
PACKAGE_FOLDERS = {"baker": "data/uma/baker24_fr", "birkholz": "data/uma/birkholz_fr"}


def panel_of(problem: dict) -> str:
    problem_id = str(problem["id"])
    if problem_id not in PANELS:
        raise ValueError(f"{problem_id} is not a molecular reaction problem")
    potential = problem.get("potential") or {}
    if potential.get("kind") != "uma":
        raise ValueError(f"{problem_id} potential is not uma")
    if potential.get("model") != "uma-s-1p1" or potential.get("task") != "omol":
        raise ValueError(f"{problem_id} needs uma-s-1p1 on task omol")
    return PANELS[problem_id]


def _xyz_frames(path: Path) -> list[tuple[list[str], list[list[float]]]]:
    lines = path.read_text(encoding="utf-8").splitlines()
    frames = []
    index = 0
    while index < len(lines):
        if not lines[index].strip():
            index += 1
            continue
        count = int(lines[index].split()[0])
        symbols = []
        positions = []
        for row in lines[index + 2 : index + 2 + count]:
            parts = row.split()
            symbols.append(parts[0])
            positions.append([float(parts[1]), float(parts[2]), float(parts[3])])
        if len(symbols) != count:
            raise ValueError(f"{path} frame is short")
        frames.append((symbols, positions))
        index += 2 + count
    return frames


def _atoms(symbols, positions):
    from ase import Atoms

    return Atoms(
        symbols=list(symbols),
        positions=positions,
        cell=[0.0, 0.0, 0.0],
        pbc=[False, False, False],
    )


def reactions(root: Path, problem: dict) -> list[dict]:
    """Every reaction of the problem, in label order, with charge and spin."""
    panel = panel_of(problem)
    folder = Path(root) / str(problem["input"]["directory"])
    found = []
    if panel == "baker":
        manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
        for row in sorted(manifest["labels"], key=lambda item: item["label"]):
            label = str(row["label"])
            found.append(
                {
                    "label": label,
                    "panel": panel,
                    "charge": int(row["charge"]),
                    "spin": int(row["spin"]),
                    "folder": str(folder / label),
                }
            )
    else:
        for cell in sorted(path for path in folder.iterdir() if path.is_dir()):
            found.append(
                {
                    "label": cell.name,
                    "panel": panel,
                    "charge": int((cell / "chg").read_text(encoding="utf-8").split()[0]),
                    "spin": int((cell / "mult").read_text(encoding="utf-8").split()[0]),
                    "folder": str(cell),
                }
            )
    expected = int(problem["sample"]["pairs"])
    if len(found) != expected:
        raise ValueError(f"{problem['id']} has {len(found)} reactions, expected {expected}")
    return found


def endpoints(reaction: dict):
    """Reactant and product of one reaction."""
    folder = Path(reaction["folder"])
    if reaction["panel"] == "baker":
        reactant, _box = read_con(folder / "reactant.con")
        product, _box = read_con(folder / "product.con")
        return reactant, product
    frames = _xyz_frames(folder / "initial.xyz")
    if len(frames) != 2:
        raise ValueError(f"{folder / 'initial.xyz'} needs a reactant and a product frame")
    return _atoms(*frames[0]), _atoms(*frames[1])


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def cache_root() -> Path:
    named = os.environ.get("OPTBENCH_MOLECULAR_CACHE", "")
    if named:
        return Path(named).expanduser().resolve()
    return (Path.home() / ".cache" / "optbench" / "molecular").resolve()


def uma_package(reaction: dict) -> Path:
    """The traced uma-s-1p1 omol package of one reaction."""
    panel = reaction["panel"]
    label = reaction["label"]
    named = os.environ.get("OPTBENCH_UMA_DIR", "")
    if named:
        base = Path(named).expanduser().resolve()
        candidates = [
            base / Path(PACKAGE_FOLDERS[panel]).name / f"{label}.pt2",
            base / PACKAGE_FOLDERS[panel] / f"{label}.pt2",
        ]
        for path in candidates:
            if path.is_file():
                return path
        raise FileNotFoundError(f"OPTBENCH_UMA_DIR has no {label}.pt2 for {panel}")
    tree = cache_root() / "tree"
    path = tree / PACKAGE_FOLDERS[panel] / f"{label}.pt2"
    if path.is_file():
        return path
    stage_packages(cache_root())
    if not path.is_file():
        raise FileNotFoundError(f"the publication archive has no {path.relative_to(tree)}")
    return path


def stage_packages(cache: Path) -> Path:
    """Fetch the pinned publication archive and extract the traced packages."""
    record = json.loads((DATA / "zenodo-record.json").read_text(encoding="utf-8"))
    archive_meta = record["archive"]
    archive = cache / str(archive_meta["filename"])
    if not archive.is_file() or _sha256(archive) != archive_meta["sha256"]:
        archive.parent.mkdir(parents=True, exist_ok=True)
        partial = archive.with_suffix(archive.suffix + ".partial")
        urllib.request.urlretrieve(str(archive_meta["url"]), partial)
        if partial.stat().st_size != int(archive_meta["bytes"]):
            raise ValueError(f"{partial} is not {archive_meta['bytes']} bytes")
        if _sha256(partial) != archive_meta["sha256"]:
            raise ValueError("publication archive checksum differs from the manifest")
        partial.replace(archive)
    tree = cache / "tree"
    tree.mkdir(parents=True, exist_ok=True)
    prefixes = tuple(folder + "/" for folder in PACKAGE_FOLDERS.values())
    with tarfile.open(archive) as bundle:
        members = [
            member
            for member in bundle.getmembers()
            if member.isfile() and member.name.startswith(prefixes) and member.name.endswith(".pt2")
        ]
        bundle.extractall(tree, members=members)
    return tree
