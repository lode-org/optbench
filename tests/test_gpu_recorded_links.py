"""A stored link into the recorded cell never lets the GPU trace write the record."""

from __future__ import annotations

import importlib.util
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
OTHER = "scratch/heptamer/min01"
# Another recorded case with links to the stages and the reactant of the cell.
READS_THE_CELL = {
    **{f"{OTHER}/{stage}": f"{CELL}/{stage}" for stage in ("band", "saddle")},
    f"{OTHER}/link.con": f"{CELL}/reactant.con",
    f"{OTHER}/result.json": {"case": {"set": "heptamer", "label": "min01"}}}
PROGRAM = """#!/usr/bin/env python3
import sys
from pathlib import Path
words = [word for flag, word in zip(sys.argv, sys.argv[1:]) if flag == "--write"]
words += [word.partition("=")[2] for word in sys.argv if word.startswith("--write=")]
for word in words:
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
# A word can carry its own flag, as in --write=<path>.
# A link without a target is a plain file there, and a word without one stays where it is.
# A link to a JSON object is a file that holds it.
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
         "scratch/baker/01_hcn/result.json": {"returncode": 0}},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
    "result with a case name beside a target in a set folder": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         f"{CELL}/saddle": "scratch/baker/01_hcn/saddle",
         "scratch/baker/01_hcn/result.json": {"case": "01_hcn", "returncode": 86}},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
    "missing name beside the cell and a note beside a shortcut in a set folder": (
        {"x/baker/keep/band": f"{CELL}/band", "x/baker/keep/saddle": f"{CELL}/saddle",
         "x/baker/keep/note.con": None},
        {"x/baker/keep/note.con": None, f"{CELL}/new.con": "new.con"},
        f"{CELL}/band", "build"),
    "link to the record and a note beside a shortcut in a set folder": (
        {"x/baker/keep/band": f"{CELL}/band", "x/baker/keep/saddle": f"{CELL}/saddle",
         "x/baker/keep/result.json": f"{CELL}/result.json", "x/baker/keep/note.con": None},
        {"x/baker/keep/note.con": None, f"{CELL}/band/out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "cell without a saddle and a target in a set folder": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         "scratch/baker/01_hcn/saddle/old.con": None},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
    "copy of the record beside the target": (
        {**LINKED, "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "missing parent step and an unnamed file beside the target": (
        {**LINKED, "scratch/other.con": None},
        {"../new.con": "new.con", f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "saddle file and an unnamed file beside a linked band": (
        {f"{CELL}/band": "scratch/band", "scratch/other.con": None},
        {f"{CELL}/saddle/out.con": "saddle/out.con"}, "scratch/band", "build"),
    "recorded cell that lost its saddle beside another case": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         "scratch/baker/01_hcn/saddle/old.con": None,
         "scratch/baker/01_hcn/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "cell without a saddle beside another recorded case": (
        {f"{CELL}/band": "scratch/heptamer/min01/band",
         "scratch/heptamer/min01/saddle/old.con": None,
         "scratch/heptamer/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/heptamer/min01/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/heptamer/min01/band", "build"),
    "recorded cell that lost its saddle on the band of another case": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         "scratch/baker/01_hcn/saddle/old.con": None,
         "scratch/baker/01_hcn/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/baker/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/baker/01_hcn/band", "build"),
    "copy of the record and a named file beside the target": (
        {**LINKED, "scratch/other.con": None,
         "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/other.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/band", "build"),
    "copy of the record in a label folder": (
        {**{f"{CELL}/{stage}": f"scratch/01_hcn/{stage}" for stage in ("band", "saddle")},
         "scratch/01_hcn/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/01_hcn/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "another case in a label folder": (
        {**{f"{CELL}/{stage}": f"scratch/min01/{stage}" for stage in ("band", "saddle")},
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/min01/band", "build"),
    "named files in the cell and in a label folder": (
        {**{f"{CELL}/{stage}": f"scratch/min01/{stage}" for stage in ("band", "saddle")},
         "scratch/min01/other.con": None,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/other.con": None, f"{CELL}/reactant.con": "reactant.con"},
        "scratch/min01/band", "build"),
    "saddle file of the cell and a named file beside the target": (
        {f"{CELL}/band": "scratch/band", "scratch/other.con": None,
         "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/other.con": None, f"{CELL}/saddle/out.con": "saddle/out.con"},
        "scratch/band", "build"),
    "linked saddle file and a missing name in a label folder": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle": "scratch/cell-saddle",
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, f"{CELL}/saddle/out.con": "saddle/out.con"},
        "scratch/min01/band", "build"),
    "linked saddle file of the cell and a named file beside the target": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "private/saddle",
         "scratch/other.con": None,
         "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/other.con": None, f"{CELL}/saddle/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "linked saddle with a link to its file and a missing name in a label folder": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle": "scratch/cell-saddle",
         "coords/s.con": None, f"{CELL}/saddle/out.con": "coords/s.con",
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, f"{CELL}/saddle/out.con": "saddle/out.con"},
        "scratch/min01/band", "build"),
    "shortcut to the cell and a band that a neighbour shares": (
        {f"{CELL}/band": "scratch/min01/band",
         "ext/case": CELL,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"ext/case/saddle/out.con": "saddle/out.con", "ext/case/band/out.con": "band/out.con"},
        "scratch/min01/band", "build"),
    "shortcut to the cell and a real saddle file": (
        {f"{CELL}/band": "scratch/min01/band",
         "ext/case": CELL,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"ext/case/saddle/out.con": "saddle/out.con"},
        "scratch/min01/band", "build"),
    "shortcut to the cell and a linked saddle file": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle": "scratch/cell-saddle",
         "ext/case": CELL,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"ext/case/saddle/out.con": "saddle/out.con"},
        "scratch/min01/band", "build"),
    "shortcut to the cell and a named file beside the target": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/saddle": "private/saddle",
         "ext/case": CELL, "scratch/other.con": None,
         "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"scratch/other.con": None, "ext/case/saddle/out.con": "saddle/out.con"},
        "scratch/band", "build"),
    "shortcut to the cell beside a placed copy of the case": (
        {f"{CELL}/band": "scratch/baker/01_hcn/band",
         "ext/case": CELL,
         "scratch/baker/01_hcn/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"ext/case/saddle/out.con": "saddle/out.con"},
        "scratch/baker/01_hcn/band", "build"),
    "real saddle with a linked folder and a missing name in a label folder": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle/images": "coords/images",
         "coords/images/out.con": None,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, f"{CELL}/saddle/images/out.con": "saddle/images/out.con"},
        "scratch/min01/band", "build"),
    "linked saddle with a linked folder and a missing name in a label folder": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle": "scratch/cell-saddle",
         f"{CELL}/saddle/images": "coords/images",
         "coords/images/out.con": None,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, f"{CELL}/saddle/images/out.con": "saddle/images/out.con"},
        "scratch/min01/band", "build"),
    "shortcut to the cell and a linked folder in its saddle": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle/images": "coords/images",
         "coords/images/out.con": None,
         "ext/case": CELL,
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, "ext/case/saddle/images/out.con": "saddle/images/out.con"},
        "scratch/min01/band", "build"),
    "linked folder of another case in the saddle": (
        {f"{CELL}/band": "scratch/min01/band",
         "scratch/min01/saddle/images": f"{CELL}/saddle/images",
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/saddle/images/out.con": "saddle/images/out.con",
         f"{CELL}/saddle/out.con": "saddle/out.con"},
        "scratch/min01/band", "build"),
    "shortcut to a linked folder in the saddle": (
        {f"{CELL}/saddle": "scratch/cell-saddle",
         f"{CELL}/saddle/images": "coords/images",
         "coords/images/out.con": None,
         "ext/images": f"{CELL}/saddle/images"},
        {"ext/images/out.con": "saddle/images/out.con",
         "ext/images/new.con": "saddle/images/new.con"},
        f"{CELL}/band", "build"),
    "shortcut to a folder that is linked twice": (
        {f"{CELL}/saddle/images": "coords/images",
         "coords/images/images": "far/images", "far/images/out.con": None,
         "ext/images": f"{CELL}/saddle/images"},
        {"ext/images/images/out.con": "saddle/images/images/out.con"},
        f"{CELL}/band", "build"),
    "shortcut to a linked folder and a missing name in a label folder": (
        {f"{CELL}/band": "scratch/min01/band",
         f"{CELL}/saddle/images": "coords/images",
         "coords/images/out.con": None,
         "ext/images": f"{CELL}/saddle/images",
         "scratch/min01/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/min01/new.con": None, "ext/images/out.con": "saddle/images/out.con"},
        "scratch/min01/band", "build"),
    "direct name of a linked folder in the saddle": (
        {f"{CELL}/saddle/images": "coords/images"},
        {"coords/images/out.con": "saddle/images/out.con",
         "coords/images/new.con": "saddle/images/new.con"},
        f"{CELL}/band", "build"),
    "direct name of a linked folder in the band": (
        {f"{CELL}/band/images": "coords/images"},
        {"coords/images/out.con": "band/images/out.con",
         "coords/images/sub/new.con": "band/images/sub/new.con"},
        f"{CELL}/band", "build"),
    "direct name of the directory that a saddle folder leads to": (
        {f"{CELL}/saddle/images": "coords/images"},
        {"coords/images": "saddle/images"},
        f"{CELL}/band", "build"),
    "direct name of a folder that both stages link to": (
        {f"{CELL}/saddle/images": "coords/images", f"{CELL}/band/images": "coords/images"},
        {"coords/images/out.con": "band/images/out.con",
         "../../../../coords/images/new.con": "band/images/new.con"},
        f"{CELL}/band", "build"),
    "direct name of a folder below two links": (
        {f"{CELL}/saddle/all": "coords", f"{CELL}/saddle/images": "coords/images"},
        {"coords/images/out.con": "saddle/images/out.con", "coords/new.con": "saddle/all/new.con"},
        f"{CELL}/band", "build"),
    "direct name of a linked folder in a linked folder": (
        {f"{CELL}/saddle": "scratch/cell-saddle",
         f"{CELL}/saddle/images": "coords/images", "coords/images/images": "far/images",
         "far/images/back": "coords/images"},
        {"far/images/out.con": "saddle/images/images/out.con",
         "coords/images/out.con": "saddle/images/out.con"},
        f"{CELL}/band", "build"),
    "direct name of a linked folder of another case": (
        {f"{CELL}/saddle/images": f"{OTHER}/saddle/images", f"{CELL}/saddle/all": "scratch",
         f"{OTHER}/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {f"{OTHER}/saddle/images/new.con": None, f"{OTHER}/new.con": None,
         f"{CELL}/saddle/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "direct name of a linked file in the saddle": (
        {"coords/note.con": None, f"{CELL}/saddle/out.con": "coords/out.con"},
        {"coords/out.con": "saddle/out.con", "coords/note.con": None},
        f"{CELL}/band", "build"),
    "direct name of a linked file in the band": (
        {"coords/note.con": None, f"{CELL}/band/out.con": "coords/out.con",
         f"{CELL}/band/images/out.con": "coords/7.con"},
        {"coords/out.con": "band/out.con", "coords/7.con": "band/images/out.con"},
        f"{CELL}/band", "build"),
    "relative name of a linked file": (
        {"coords/note.con": None, f"{CELL}/saddle/out.con": "coords/out.con"},
        {"../../../../coords/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "flag with the name of a linked file": (
        {"coords/note.con": None, f"{CELL}/saddle/out.con": "coords/out.con",
         f"{CELL}/band/out.con": "coords/band.con"},
        {"--write=coords/out.con": "saddle/out.con",
         "--write=../../../../coords/band.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "linked file in a linked folder in the saddle": (
        {f"{CELL}/saddle/images": "coords/images", "far/note.con": None,
         "coords/images/out.con": "far/out.con",
         "coords/images/in.con": None, "ext/in.con": "coords/images/in.con"},
        {"coords/images/out.con": "saddle/images/out.con", "ext/in.con": "saddle/images/in.con"},
        f"{CELL}/band", "build"),
    "linked file in a linked folder in the band": (
        {f"{CELL}/band/images": "coords/images", "far/note.con": None,
         "coords/images/out.con": "far/out.con"},
        {"../../../../coords/images/out.con": "band/images/out.con"},
        f"{CELL}/band", "build"),
    "direct name of a linked file in a linked folder": (
        {f"{CELL}/saddle/images": "coords/images", "far/note.con": None,
         "coords/images/out.con": "far/out.con"},
        {"far/out.con": "saddle/images/out.con", "far/note.con": None},
        f"{CELL}/band", "build"),
    "links to one file in a linked folder": (
        {f"{CELL}/saddle/images": "coords/images", "far/r.con": None,
         "coords/images/a.con": "far/r.con", "coords/images/b.con": "far/r.con",
         "coords/images/c.con": "coords/images/out.con"},
        {"coords/images/a.con": "saddle/images/a.con",
         "coords/images/b.con": "saddle/images/b.con",
         "coords/images/c.con": "saddle/images/c.con"},
        f"{CELL}/band", "build"),
    "circle of links in a linked folder and a linked file": (
        {f"{CELL}/saddle/images": "coords/images", "coords/note.con": None,
         "coords/images/loop.con": "coords/images/loop.con",
         f"{CELL}/band/out.con": "coords/out.con"},
        {"coords/images/loop.con/new.con": "saddle/images/loop.con/new.con",
         "coords/out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "linked file that leads to another link": (
        {"store/note.con": None, "coords/out.con": "store/out.con",
         f"{CELL}/saddle/out.con": "coords/out.con", f"{CELL}/band/out.con": "store/band.con",
         "ext/b.con": "store/band.con"},
        {"coords/out.con": "saddle/out.con", "ext/b.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "missing files that both stages link to": (
        {"coords/note.con": None,
         f"{CELL}/band/images/a.con": "coords/a.con", f"{CELL}/saddle/a.con": "coords/a.con",
         f"{CELL}/saddle/b.con": "coords/b.con", f"{CELL}/band/b.con": "coords/b.con"},
        {"coords/a.con": "saddle/a.con", "coords/b.con": "band/b.con"},
        f"{CELL}/band", "build"),
    "linked folder and a linked file beside it": (
        {f"{CELL}/saddle/images": "coords/images", "coords/note.con": None,
         f"{CELL}/band/a.con": "coords/images/out.con", f"{CELL}/band/b.con": "coords/b.con"},
        {"coords/images/out.con": "saddle/images/out.con", "coords/b.con": "band/b.con"},
        f"{CELL}/band", "build"),
    "linked file in a folder that both stages link to": (
        {f"{CELL}/band/old/images": "coords/images", f"{CELL}/saddle/images": "coords/images",
         "far/note.con": None, "coords/images/out.con": "far/out.con"},
        {"far/out.con": "saddle/images/out.con"},
        f"{CELL}/band", "build"),
    "linked files of another case": (
        {f"{OTHER}/saddle/near.con": None, f"{OTHER}/in.con": None, "coords/note.con": None,
         f"{CELL}/saddle/near.con": f"{OTHER}/saddle/near.con",
         f"{CELL}/saddle/in.con": f"{OTHER}/in.con", f"{CELL}/saddle/out.con": "coords/out.con",
         f"{OTHER}/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {f"{OTHER}/saddle/near.con": None, f"{OTHER}/in.con": None,
         "coords/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "linked file in the linked saddle of another case": (
        {f"{OTHER}/saddle": "scratch/tight", "coords/note.con": None,
         f"{CELL}/saddle/near.con": f"{OTHER}/saddle/near.con",
         f"{CELL}/saddle/out.con": "coords/out.con",
         f"{OTHER}/result.json": {"case": {"set": "heptamer", "label": "min01"}}},
        {"scratch/tight/near.con": None, "coords/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "link to the program and a linked file": (
        {f"{CELL}/saddle/gprn": "build/gprn", "coords/note.con": None,
         f"{CELL}/saddle/out.con": "coords/out.con"},
        {"coords/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "file beside the cell and links above the cell and its stages": (
        {f"{CELL}/band": "scratch/band", f"{CELL}/band/up": "scratch",
         f"{CELL}/saddle/up": "campaign", f"{CELL}/saddle/cell": CELL},
        {"campaign/new.con": None, "scratch/new.con": None,
         f"{CELL}/saddle/out.con": "saddle/out.con"},
        f"{CELL}/band", "build"),
    "program in a linked folder": (
        {f"{CELL}/saddle/build": "build"},
        {f"{CELL}/saddle/out.con": "saddle/out.con", "build/new.con": "saddle/build/new.con"},
        f"{CELL}/band", "build"),
    "missing name in the cell and a file of the linked band": (
        {**LINKED, "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {f"{CELL}/new.con": "new.con", f"{CELL}/band/out.con": "band/out.con"},
        f"{CELL}/band", "build"),
    "link into the target and a note beside a shortcut with a record": (
        {**LINKED, **SHORTCUT, "keep/note.con": None,
         f"{CELL}/reactant.con": "scratch/reactant.con",
         "scratch/result.json": {"case": {"set": "baker", "label": "01_hcn"}},
         "keep/result.json": {"case": {"set": "baker", "label": "01_hcn"}}},
        {"keep/note.con": None, f"{CELL}/reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "missing name on the target and a band file": (
        LINKED, {"scratch/new.con": None, f"{CELL}/band/out.con": "band/out.con"},
        "scratch/band", "build"),
    "link to the reactant beside another case": (
        READS_THE_CELL,
        {f"{OTHER}/link.con": "reactant.con", f"{CELL}/reactant.con": "reactant.con"},
        f"{CELL}/band", "build"),
    "link to the reactant on the band of another case": (
        READS_THE_CELL,
        {f"{OTHER}/link.con": "reactant.con", f"{CELL}/reactant.con": "reactant.con"},
        f"{OTHER}/band", "build"),
}
# These cells hold no reactant.
BARE = ("missing name beside a product and a note beside a shortcut",
        "missing name in a cell without a file and a note beside a shortcut")
# This cell holds no saddle.
ONE_STAGE = ("cell without a saddle and a target in a set folder",
             "recorded cell that lost its saddle beside another case",
             "cell without a saddle beside another recorded case",
             "recorded cell that lost its saddle on the band of another case")
# The scratch target or the shortcut lies in a folder with the name of a set.
IN_A_SET = tuple(name for name in CASES if name.endswith("in a set folder"))
# The command alone does not tell these cells.
RECORD_ONLY = (
    "link beside the target to the reactant and the reactant",
    "missing name on the target beside an unnamed file",
    "stage file and a missing name beside an unnamed file",
    "target stage file and a missing name beside an unnamed file",
    "saddle file and a missing name beside an unnamed file",
    "missing name on the target beside a reactant",
    "missing name on the target beside a result",
    "missing name on a target in a set and the result in the cell",
    "missing name in a cell without a file and a note beside a shortcut",
    "link beside a shortcut to the reactant and a note there",
    "link to the reactant beside a second shortcut",
    "copy of the record beside the target",
    "recorded cell that lost its saddle beside another case",
    "cell without a saddle beside another recorded case",
    "recorded cell that lost its saddle on the band of another case",
    "copy of the record and a named file beside the target",
    "copy of the record in a label folder",
    "another case in a label folder",
    "named files in the cell and in a label folder",
    "saddle file of the cell and a named file beside the target",
    "linked saddle file and a missing name in a label folder",
    "linked saddle file of the cell and a named file beside the target",
    "linked saddle with a link to its file and a missing name in a label folder",
    "shortcut to the cell and a band that a neighbour shares",
    "shortcut to the cell and a real saddle file",
    "shortcut to the cell and a linked saddle file",
    "shortcut to the cell and a named file beside the target",
    "shortcut to the cell beside a placed copy of the case",
    "real saddle with a linked folder and a missing name in a label folder",
    "linked saddle with a linked folder and a missing name in a label folder",
    "shortcut to the cell and a linked folder in its saddle",
    "linked folder of another case in the saddle",
    "shortcut to a linked folder and a missing name in a label folder",
    "missing name in the cell and a file of the linked band",
    "link into the target and a note beside a shortcut with a record",
    "missing name on the target and a band file",
    "file beside the cell and links above the cell and its stages",
    "link to the reactant beside another case",
    "link to the reactant on the band of another case",
    "link to the record and a note beside a shortcut in a set folder",
    *(name for name in IN_A_SET if "target" in name))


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


def _replay(root: Path, name: str, cell: str = CELL, stored: str | None = CELL) -> None:
    """Replay one layout in this cell, then check the record and each file it writes."""
    links, words, reference, build = json.loads(json.dumps(CASES[name]).replace(CELL, cell))
    stages = ("band",) if name in ONE_STAGE else ("band", "saddle")
    for stage in stages:
        if f"{cell}/{stage}" not in links:
            (root / cell / stage).mkdir(parents=True)
    for link, target in links.items():
        (root / link).parent.mkdir(parents=True, exist_ok=True)
        if not isinstance(target, str):
            (root / link).write_text(json.dumps(target) if target else "input", encoding="utf-8")
            continue
        if not target.endswith((".con", ".json", "/gprn")):
            (root / target).mkdir(parents=True, exist_ok=True)
        (root / link).symlink_to(root / target)
    (root / cell / "band/images/sub").mkdir(parents=True, exist_ok=True)
    records = [root / cell / path for path in (
        "band/images/out.con", *(f"{stage}/out.con" for stage in stages), "reactant.con")]
    if name in BARE:
        records.pop()
    records += [root / link / "out.con" for link in links if link.endswith("images")]
    for record in records:
        record.write_text("recorded", encoding="utf-8")
    if stored:
        _case_record(root / cell, stored)
    program = _script(root / build / "gprn", PROGRAM)
    argv = [str(program), "--mlflow-store", "mlruns", "--mlflow-experiment", "board"]
    for word in words:
        flag, equals, body = word.rpartition("=")
        path = body if body.startswith("..") else f"{root}/{body}"
        argv += [flag + equals + path] if flag else ["--write", path]
    (root / cell / "band/gprn.argv.json").write_text(json.dumps(argv), encoding="utf-8")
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


@pytest.mark.parametrize("name", CASES)
def test_a_link_to_the_record_writes_the_fresh_cell(tmp_path: Path, name: str) -> None:
    """The replay writes each file below its own output and leaves the record."""
    _replay(tmp_path.resolve(), name)


@pytest.mark.parametrize("name", IN_A_SET)
@pytest.mark.parametrize("cell,stored", [
    ("campaign/heptamer/min01", "campaign/heptamer/min01"),
    ("moved/01_hcn", "campaign/baker/01_hcn"),
])
def test_a_case_record_keeps_a_cell_outside_baker(
        tmp_path: Path, cell: str, stored: str, name: str) -> None:
    """A case record keeps the recorded cell when a neighbour sits in a baker folder."""
    _replay(tmp_path.resolve(), name, cell, stored)


@pytest.mark.parametrize("name", [name for name in CASES if name not in RECORD_ONLY])
def test_the_command_tells_a_cell_without_a_case_record(tmp_path: Path, name: str) -> None:
    """The files in the command find the cell when no case record is there."""
    _replay(tmp_path.resolve(), name, stored=None)


@pytest.mark.parametrize("name", [
    "copy of the record beside the target",
    "copy of the record and a named file beside the target",
    "another case in a label folder",
    "saddle file of the cell and a named file beside the target",
    "linked saddle file and a missing name in a label folder",
    "linked saddle file of the cell and a named file beside the target",
    "linked saddle with a link to its file and a missing name in a label folder",
    "shortcut to the cell and a band that a neighbour shares",
    "shortcut to the cell and a real saddle file",
    "shortcut to the cell and a linked saddle file",
    "shortcut to the cell and a named file beside the target",
    "real saddle with a linked folder and a missing name in a label folder",
    "linked saddle with a linked folder and a missing name in a label folder",
    "shortcut to the cell and a linked folder in its saddle",
    "linked folder of another case in the saddle",
    "shortcut to a linked folder and a missing name in a label folder",
    "missing name in the cell and a file of the linked band",
    "link into the target and a note beside a shortcut with a record",
    "direct name of a linked folder in the saddle",
    "direct name of a linked folder in the band",
    "direct name of a linked folder in a linked folder",
    "direct name of a linked folder of another case",
    "direct name of a linked file in the saddle",
    "direct name of a linked file in the band",
    "linked file in a linked folder in the saddle",
    "linked files of another case",
])
def test_a_moved_cell_keeps_its_reactant_when_the_target_holds_the_record(
        tmp_path: Path, name: str) -> None:
    """Another case record outside its set folder does not take a moved cell."""
    _replay(tmp_path.resolve(), name, "moved/01_hcn", "campaign/baker/01_hcn")


@pytest.mark.parametrize("name", [
    "recorded cell that lost its saddle beside another case",
    "recorded cell that lost its saddle on the band of another case",
])
def test_a_cell_that_lost_its_saddle_keeps_its_reactant(tmp_path: Path, name: str) -> None:
    """Another recorded case that still has both stages does not take this cell."""
    _replay(tmp_path.resolve(), name, "campaign/heptamer/min01", "campaign/heptamer/min01")


@pytest.mark.parametrize("name", [
    "copy of the record in a label folder",
    "another case in a label folder",
    "missing name on the target and a band file",
    "linked saddle file and a missing name in a label folder",
    "linked saddle with a link to its file and a missing name in a label folder",
    "shortcut to the cell and a band that a neighbour shares",
    "shortcut to the cell and a real saddle file",
    "shortcut to the cell and a linked saddle file",
    "real saddle with a linked folder and a missing name in a label folder",
    "linked saddle with a linked folder and a missing name in a label folder",
    "shortcut to the cell and a linked folder in its saddle",
    "linked folder of another case in the saddle",
    "shortcut to a linked folder and a missing name in a label folder",
    "direct name of a linked folder in the saddle",
    "direct name of a linked folder in the band",
    "direct name of a linked folder in a linked folder",
    "direct name of a linked folder of another case",
    "direct name of a linked file in the saddle",
    "direct name of a linked file in the band",
    "linked file in a linked folder in the saddle",
    "linked files of another case",
])
def test_a_renamed_cell_with_its_case_record_stays_the_recorded_cell(
        tmp_path: Path, name: str) -> None:
    """The files in the command find a cell that lost its label, also beside a label folder."""
    _replay(tmp_path.resolve(), name, "moved/old", "campaign/baker/01_hcn")


def test_a_circle_of_links_stays_beside_a_linked_file(tmp_path: Path) -> None:
    """A link that leads into a circle opens no file, so the replay gives it no place."""
    root = tmp_path.resolve()
    links = {f"{CELL}/saddle/images": "coords/images", f"{CELL}/saddle/out.con": "coords/out.con",
             f"{CELL}/saddle/self.con": "far/self.con", f"{CELL}/band/a.con": "far/a.con",
             "coords/images/b.con": "far/b.con", "far/self.con": "far/self.con",
             "far/a.con": "far/b.con", "far/b.con": "far/a.con"}
    for folder in (f"{CELL}/band", f"{CELL}/saddle", "coords/images", "far"):
        (root / folder).mkdir(parents=True)
    for link, target in links.items():
        (root / link).symlink_to(root / target)
    spec = importlib.util.spec_from_file_location("replayed", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    names = ("far/self.con", "far/a.con", "far/b.con", "coords/images/b.con", "coords/out.con")
    argv = ["/gprn", *(f"{root}/{name}" for name in names)]
    done = module.replay_command(argv, root / CELL / "band", root / "fresh")
    assert done == [*argv[:-1], f"{root}/fresh/saddle/out.con"]
