"""A stored link into the recorded cell never lets the GPU trace write the record."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "optbench/engines/recorded/vendor/scripts/diagnose_native_gpu_signal.py"
CELL = "campaign/baker/01_hcn"
KEEP = {"keep/band": f"{CELL}/band"}
LINKED = {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "scratch/saddle"}
SHORTCUT = {"keep/band": f"{CELL}/band", "keep/saddle": f"{CELL}/saddle"}
PROGRAM = """#!/usr/bin/env python3
import sys
from pathlib import Path
for flag, word in zip(sys.argv, sys.argv[1:]):
    if flag == "--write":
        Path(word).parent.mkdir(parents=True, exist_ok=True)
        Path(word).write_text("wrote", encoding="utf-8")
"""
DEBUGGER = """#!/bin/sh
while [ "$1" != "--args" ]; do shift; done
shift
exec "$@"
"""

# Each case gives the links, and for each stored word the file it has to write.
# Words and links are relative to the test directory, except words that start with "..".
# A link without a target is a plain file there, and a word without one stays where it is.
CASES = {
    "file link beside a shortcut reference": (
        {**KEEP, "saddle.con": f"{CELL}/saddle/out.con"},
        {"keep/band/out.con": "band/out.con", "saddle.con": "saddle/out.con"},
        "keep/band", "build"),
    "cell file link beside a shortcut reference": (
        {**KEEP, "in.con": f"{CELL}/reactant.con"},
        {"keep/band/out.con": "band/out.con", "in.con": "reactant.con"},
        "keep/band", "build"),
    "two shortcuts and a file of the cell": (
        {**KEEP, "keep/saddle": f"{CELL}/saddle"},
        {"keep/band/out.con": "band/out.con", "keep/saddle/out.con": "saddle/out.con",
         f"{CELL}/reactant.con": "reactant.con"},
        "keep/band", "build"),
    "two shortcuts and the plain reference": (
        {**KEEP, "tight": f"{CELL}/saddle"},
        {"keep/band/out.con": "band/out.con", "tight/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "climb out of a directory inside the band": (
        {"deep": f"{CELL}/band/images/sub"},
        {"deep/../out.con": "band/images/out.con",
         "../../../../deep/../../out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "climb out of a saddle shortcut": (
        {"tight": f"{CELL}/saddle"},
        {"tight/../band/out.con": "band/out.con",
         "../../../../tight/../reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "linked band with files beside its target": (
        {f"{CELL}/band": "scratch/band"},
        {f"{CELL}/band/out.con": "band/out.con", f"{CELL}/reactant.con": "reactant.con",
         "scratch/a.con": None, "scratch/b.con": None},
        f"{CELL}/band", "build"),
    "linked band with the program beside its target": (
        {f"{CELL}/band": "scratch/band"},
        {f"{CELL}/band/out.con": "band/out.con"},
        f"{CELL}/band", "scratch"),
    "climb out of a linked band beside a shortcut reference": (
        {f"{CELL}/band": "scratch/band", **KEEP},
        {"keep/band/../reactant.con": "reactant.con", f"{CELL}/saddle/out.con": "saddle/out.con"},
        "keep/band", "build"),
    "climb out of a linked band with the target as reference": (
        {f"{CELL}/band": "scratch/band", "hcn": f"{CELL}/band"},
        {"hcn/../saddle/out.con": "saddle/out.con", f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "linked band and saddle with the target as reference": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "scratch/saddle"},
        {f"{CELL}/band/out.con": "band/out.con", f"{CELL}/saddle/out.con": "saddle/out.con",
         "../reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "shortcut to a linked band and a saddle file": (
        {f"{CELL}/band": "scratch/run", f"{CELL}/saddle": "scratch/tight",
         "b.con": f"{CELL}/saddle/out.con", "campaign/baker/c.con": f"{CELL}/reactant.con",
         "hcn": f"{CELL}/band/images", "keep/band": f"{CELL}/band"},
        {"b.con": "saddle/out.con", "../../../../campaign/baker/c.con": "reactant.con"},
        "keep/band", "build"),
    "shortcut to linked stages and the plain cell": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "scratch/tight",
         "b.con": "inputs/in.con", "campaign/baker/c.con": f"{CELL}/band/out.con",
         "ext/deep": f"{CELL}/band/images/sub", "case": CELL,
         "campaign/baker/run": f"{CELL}/band", "keep/band": f"{CELL}/band",
         "keep/saddle": f"{CELL}/saddle"},
        {"keep/saddle/../out.con": "out.con",
         "../../../../campaign/baker/01_hcn/band/new.con": "band/new.con",
         "../../../../campaign/baker/01_hcn/reactant.con": "reactant.con",
         f"{CELL}/reactant.con": "reactant.con"},
        "keep/band", "build"),
    "linked stages and a link to the reactant": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "scratch/tight",
         "ext/a.con": f"{CELL}/reactant.con", "imgs": f"{CELL}/saddle",
         "campaign/baker/run": f"{CELL}/saddle"},
        {"campaign/baker/run/reactant.con": "saddle/reactant.con",
         "ext/a.con": "reactant.con", "campaign/baker/run/out.con": "saddle/out.con",
         "imgs/../reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "plain cell named directly beside an outside shortcut": (
        {f"{CELL}/saddle": "scratch/tight", "b.con": f"{CELL}/band/out.con",
         "campaign/baker/c.con": f"{CELL}/reactant.con", "case": CELL,
         "keep/band": f"{CELL}/band", "keep/saddle": f"{CELL}/saddle"},
        {"../../../../b.con": "band/out.con", "keep/saddle/../reactant.con": "reactant.con",
         "campaign/baker/c.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "target as reference and a shortcut to the cell": (
        {f"{CELL}/band": "scratch/band", "ext/deep": CELL,
         "keep/band": f"{CELL}/band", "keep/saddle": f"{CELL}/saddle"},
        {"ext/deep/reactant.con": "reactant.con", "keep/saddle/../reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "linked stages with the target as reference and a shortcut to the cell": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "scratch/saddle", "ext/deep": CELL,
         "keep/band": f"{CELL}/band", "keep/saddle": f"{CELL}/saddle"},
        {"ext/deep/reactant.con": "reactant.con", "keep/saddle/../reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "file link beside an outside shortcut": (
        {"keep/band": f"{CELL}/band", "keep/saddle": f"{CELL}/saddle",
         "keep/note.txt": f"{CELL}/reactant.con"},
        {f"{CELL}/reactant.con": "reactant.con", "keep/saddle/../band/out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "file beside an outside shortcut": (
        {**KEEP, "keep/saddle": f"{CELL}/saddle", "keep/note.con": None},
        {"keep/note.con": None, "keep/band/out.con": "band/out.con",
         f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "file link to the cell and a file beside an outside shortcut": (
        {**KEEP, "keep/saddle": f"{CELL}/saddle", "keep/note.con": None,
         "ext/a.con": f"{CELL}/reactant.con"},
        {"keep/note.con": None, "ext/a.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "file beside the target and the target as reference": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "scratch/saddle",
         "scratch/note.con": None, "b.con": f"{CELL}/reactant.con"},
        {"b.con": "reactant.con", f"{CELL}/band/out.con": "band/out.con"},
        "scratch/band", "build"),
    "file beside a shortcut reference": (
        {**KEEP, "keep/saddle": f"{CELL}/saddle", "keep/note.con": None},
        {f"{CELL}/reactant.con": "reactant.con", "keep/saddle/../band/new.con": "band/new.con"},
        "keep/band", "build"),
    "file that an earlier wrong replay left": (
        {"a/b/c/keep/band": f"{CELL}/band", "a/b/c/keep/saddle": f"{CELL}/saddle",
         "a/campaign/baker/01_hcn/band/new.con": None},
        {"../../../../campaign/baker/01_hcn/band/new.con": "band/new.con",
         f"{CELL}/reactant.con": "reactant.con"},
        "a/b/c/keep/band", "build"),
    "shortcut to the cell and a relative link": (
        {**KEEP, "keep/saddle": f"{CELL}/saddle", "ext/deep": CELL,
         "b.con": f"{CELL}/saddle/out.con"},
        {"ext/deep/band/out.con": "band/out.con", "../../../../b.con": "saddle/out.con"},
        "keep/band", "build"),
    "relative paths and a shortcut reference": (
        {f"{CELL}/band": "scratch/run", **KEEP, "keep/saddle": f"{CELL}/saddle"},
        {"../../../../campaign/baker/01_hcn/saddle/../band/out.con": "band/out.con",
         "../../../../campaign/baker/01_hcn/reactant.con": "reactant.con"},
        "keep/band", "build"),
    "parent step into a folder beside the scratch target": (
        {**LINKED, "scratch/notes/marker": "inputs/in.con"},
        {"../notes/new.con": "notes/new.con", f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "parent step to a file beside the scratch target": (
        {**LINKED, "scratch/side/notes.con": None},
        {"../side/notes.con": "side/notes.con", f"{CELL}/reactant.con": "reactant.con",
         f"{CELL}/band/out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "reactant is a link to a file in another directory": (
        {**LINKED, "coords/r.con": None, f"{CELL}/reactant.con": "coords/r.con"},
        {f"{CELL}/reactant.con": "reactant.con", f"{CELL}/band/out.con": "band/out.con"},
        "scratch/band", "build"),
    "reactant is a link and a parent step beside the target": (
        {**LINKED, "coords/r.con": None, f"{CELL}/reactant.con": "coords/r.con",
         "scratch/extra/note.con": None},
        {f"{CELL}/reactant.con": "reactant.con", "../extra/new.con": "extra/new.con"},
        "scratch/band", "build"),
    "reactant is a link to a file beside the target": (
        {**LINKED, "scratch/r.con": None, f"{CELL}/reactant.con": "scratch/r.con",
         f"{CELL}/product.con": None},
        {f"{CELL}/reactant.con": "reactant.con", f"{CELL}/product.con": "product.con"},
        "scratch/band", "build"),
    "outside link to a reactant that is a link": (
        {**LINKED, "coords/r.con": None, f"{CELL}/reactant.con": "coords/r.con",
         "b.con": f"{CELL}/reactant.con"},
        {"b.con": "reactant.con", f"{CELL}/band/out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "link beside the target to the reactant and the reactant": (
        {**LINKED, "scratch/a.con": f"{CELL}/reactant.con"},
        {"scratch/a.con": "reactant.con", f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "link beside the target to the reactant and the plain reference": (
        {**LINKED, "scratch/a.con": f"{CELL}/reactant.con"},
        {"scratch/a.con": "reactant.con", f"{CELL}/reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "missing name beside an empty target": (
        LINKED, {"scratch/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "missing name on the target beside an unnamed file": (
        {**LINKED, "scratch/other.con": None},
        {"scratch/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "stage file and a missing name beside an unnamed file": (
        {**LINKED, "scratch/other.con": None},
        {"scratch/new.con": None, f"{CELL}/band/out.con": "band/out.con",
         f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "target stage file and a missing name beside an unnamed file": (
        {**LINKED, "scratch/other.con": None},
        {"scratch/new.con": None, "scratch/band/out.con": "band/out.con",
         f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "saddle file and a missing name beside an unnamed file": (
        {**LINKED, "scratch/other.con": None},
        {"scratch/new.con": None, "scratch/saddle/out.con": "saddle/out.con",
         f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "missing name on the target beside a reactant": (
        {**LINKED, "scratch/reactant.con": None},
        {"scratch/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "missing name on the target beside a result": (
        {**LINKED, "scratch/result.json": None},
        {"scratch/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "missing name on a target in a set and the result in the cell": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         f"{CELL}/saddle": "scratch/baker/01_hcn/saddle",
         "scratch/baker/01_hcn/other.con": None, f"{CELL}/result.json": None},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
    "missing name beside the cell and a note beside a shortcut": (
        {**SHORTCUT, "keep/note.con": None},
        {"keep/note.con": None, f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "missing name beside a linked cell and a note beside a shortcut": (
        {**LINKED, **SHORTCUT, "keep/note.con": None},
        {"keep/note.con": None, f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "missing name beside a product and a note beside a shortcut": (
        {**SHORTCUT, "keep/note.con": None, f"{CELL}/product.con": None},
        {"keep/note.con": None, f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "missing name in a cell without a file and a note beside a shortcut": (
        {**SHORTCUT, "keep/note.con": None},
        {"keep/note.con": None, f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "missing name beside the cell and a reactant beside a shortcut": (
        {**SHORTCUT, "keep/reactant.con": None},
        {"keep/reactant.con": None, f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "link beside a shortcut to the reactant and a note there": (
        {**SHORTCUT, "keep/note.con": None, "keep/a.con": f"{CELL}/reactant.con"},
        {"keep/note.con": None, "keep/a.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "link to the reactant beside a second shortcut": (
        {f"{CELL}/band": "scratch/run", **SHORTCUT, "band": f"{CELL}/band",
         "saddle": f"{CELL}/saddle", "b.con": f"{CELL}/reactant.con"},
        {"b.con": "reactant.con"}, "keep/band", "build"),
    "missing name on a target in a set folder": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         f"{CELL}/saddle": "scratch/baker/01_hcn/saddle",
         "scratch/baker/01_hcn/other.con": None},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
    "plain result beside a target in a set folder": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         f"{CELL}/saddle": "scratch/baker/01_hcn/saddle",
         "scratch/baker/01_hcn/result.json": None},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
}
# These cells hold no reactant.
BARE = ("missing name beside a product and a note beside a shortcut",
        "missing name in a cell without a file and a note beside a shortcut")


def _case_record(folder: Path, cell: str) -> None:
    """Store the case record that the native runner writes in a cell."""
    parts = Path(cell).parts
    record = {"case": {"set": parts[-2], "label": parts[-1]}, "settings": {}, "status": "finished"}
    (folder / "result.json").write_text(json.dumps(record), encoding="utf-8")


def _script(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    path.chmod(0o755)
    return path


@pytest.mark.parametrize("name", CASES)
def test_a_link_to_the_record_writes_the_fresh_cell(tmp_path: Path, name: str) -> None:
    """The replay writes each file below its own output and leaves the record."""
    root = tmp_path.resolve()
    links, words, reference, build = CASES[name]
    for stage in ("band", "saddle"):
        if f"{CELL}/{stage}" not in links:
            (root / CELL / stage).mkdir(parents=True)
    for link, target in links.items():
        (root / link).parent.mkdir(parents=True, exist_ok=True)
        if target is None:
            (root / link).write_text("input", encoding="utf-8")
            continue
        if not target.endswith(".con"):
            (root / target).mkdir(parents=True, exist_ok=True)
        (root / link).symlink_to(root / target)
    (root / CELL / "band/images/sub").mkdir(parents=True, exist_ok=True)
    records = [root / CELL / path for path in (
        "band/out.con", "band/images/out.con", "saddle/out.con", "reactant.con")]
    if name in BARE:
        records.pop()
    for record in records:
        record.write_text("recorded", encoding="utf-8")
    _case_record(root / CELL, CELL)
    program = _script(root / build / "gprn", PROGRAM)
    stored = [str(program), "--mlflow-store", "mlruns", "--mlflow-experiment", "board"]
    for word in words:
        stored += ["--write", word if word.startswith("..") else f"{root}/{word}"]
    (root / CELL / "band/gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    fresh = root / "fresh"
    command = [str(SCRIPT), "--argv", str(root / reference / "gprn.argv.json"),
               "--output", str(fresh), "--debugger", str(_script(root / "debugger", DEBUGGER))]
    done = subprocess.run([sys.executable, "-I", *command], cwd=root, capture_output=True,
                          text=True, check=False)
    assert done.returncode == 0, done.stderr
    assert [record.read_text(encoding="utf-8") for record in records] == ["recorded"] * len(records)
    for word, landed in words.items():
        path = fresh / landed if landed else root / word
        assert path.read_text(encoding="utf-8") == "wrote"


@pytest.mark.parametrize("cell,stored", [
    ("campaign/heptamer/min01", "campaign/heptamer/min01"),
    ("moved/01_hcn", "campaign/baker/01_hcn"),
])
def test_a_case_record_keeps_a_cell_outside_baker(tmp_path: Path, cell: str, stored: str) -> None:
    """A case record keeps the recorded cell when the scratch target sits in a baker folder."""
    root = tmp_path.resolve()
    target = "scratch/baker/01_hcn"
    (root / target / "band").mkdir(parents=True)
    (root / target / "saddle").mkdir(parents=True)
    (root / target / "other.con").write_text("input", encoding="utf-8")
    (root / cell).mkdir(parents=True)
    (root / cell / "band").symlink_to(root / target / "band")
    (root / cell / "saddle").symlink_to(root / target / "saddle")
    records = [root / cell / path for path in ("band/out.con", "saddle/out.con", "reactant.con")]
    for record in records:
        record.write_text("recorded", encoding="utf-8")
    _case_record(root / cell, stored)
    program = _script(root / "build" / "gprn", PROGRAM)
    command_words = [str(program), "--mlflow-store", "mlruns", "--mlflow-experiment", "board",
                     "--write", str(root / target / "new.con"),
                     "--write", str(root / cell / "reactant.con")]
    (root / cell / "band/gprn.argv.json").write_text(json.dumps(command_words), encoding="utf-8")
    fresh = root / "fresh"
    command = [str(SCRIPT), "--argv", str(root / target / "band/gprn.argv.json"),
               "--output", str(fresh), "--debugger", str(_script(root / "debugger", DEBUGGER))]
    done = subprocess.run([sys.executable, "-I", *command], cwd=root, capture_output=True,
                          text=True, check=False)
    assert done.returncode == 0, done.stderr
    assert [record.read_text(encoding="utf-8") for record in records] == ["recorded"] * 3
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"
    assert (root / target / "new.con").read_text(encoding="utf-8") == "wrote"
