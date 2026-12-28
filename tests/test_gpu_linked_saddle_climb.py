"""The GPU trace keeps a climb out of a linked saddle in the fresh cell."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "optbench/engines/recorded/vendor/scripts/diagnose_native_gpu_signal.py"


def _tools(tmp_path: Path) -> tuple[Path, Path]:
    program = tmp_path / "gprn"
    program.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args = sys.argv\n"
        "destination = args[args.index('--output') + 1]\n"
        "open(destination, 'w', encoding='utf-8').write('wrote')\n",
        encoding="utf-8",
    )
    program.chmod(0o755)
    debugger = tmp_path / "debugger"
    debugger.write_text(
        "#!/bin/sh\nwhile [ \"$1\" != \"--args\" ]; do shift; done\nshift\nexec \"$@\"\n",
        encoding="utf-8",
    )
    debugger.chmod(0o755)
    return program, debugger


def _run(tmp_path: Path, band: Path, stored: list[str]) -> Path:
    program, debugger = _tools(tmp_path)
    command = [str(program), *stored]
    (band / "gprn.argv.json").write_text(json.dumps(command), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = subprocess.run(
        [sys.executable, "-I", str(SCRIPT), "--argv", str(band / "gprn.argv.json"),
         "--output", str(fresh), "--debugger", str(debugger)],
        cwd=tmp_path, capture_output=True, text=True, check=False,
    )
    assert done.returncode == 0, done.stderr
    return fresh


def test_a_climb_out_of_a_linked_saddle_lands_in_the_fresh_band(tmp_path: Path) -> None:
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    recorded = band / "out.con"
    recorded.write_text("recorded\n", encoding="utf-8")
    tight = tmp_path / "tight"
    tight.mkdir()
    (tight / "out.con").write_text("recorded-saddle\n", encoding="utf-8")
    (cell / "saddle").symlink_to(tight)
    fresh = _run(tmp_path, band, ["--output", "../saddle/../band/out.con"])
    assert recorded.read_text(encoding="utf-8") == "recorded\n"
    assert (tight / "out.con").read_text(encoding="utf-8") == "recorded-saddle\n"
    assert not (tmp_path / "band" / "out.con").exists()
    assert (fresh / "band" / "out.con").read_text(encoding="utf-8") == "wrote"


def test_a_climb_out_of_an_outside_shortcut_lands_in_the_fresh_saddle(tmp_path: Path) -> None:
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    saddle = cell / "saddle"
    band.mkdir(parents=True)
    saddle.mkdir()
    (band / "out.con").write_text("recorded\n", encoding="utf-8")
    (saddle / "out.con").write_text("recorded-saddle\n", encoding="utf-8")
    shortcut = tmp_path / "hcn"
    shortcut.symlink_to(band)
    stored = str(shortcut / ".." / "saddle" / "out.con")
    fresh = _run(tmp_path, band, ["--output", stored])
    assert (band / "out.con").read_text(encoding="utf-8") == "recorded\n"
    assert (saddle / "out.con").read_text(encoding="utf-8") == "recorded-saddle\n"
    assert not (tmp_path / "saddle").exists()
    assert (fresh / "saddle" / "out.con").read_text(encoding="utf-8") == "wrote"


def test_an_outside_shortcut_to_a_linked_band_keeps_the_cell(tmp_path: Path) -> None:
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    saddle = cell / "saddle"
    band.mkdir(parents=True)
    saddle.mkdir()
    (band / "out.con").write_text("recorded\n", encoding="utf-8")
    (saddle / "out.con").write_text("recorded-saddle\n", encoding="utf-8")
    target = tmp_path / "real-band"
    band.rename(target)
    band.symlink_to(target)
    shortcut = tmp_path / "hcn"
    shortcut.symlink_to(target)
    fresh = _run(tmp_path, band, ["--output", f"{shortcut}/../saddle/out.con"])
    assert (band / "out.con").read_text(encoding="utf-8") == "recorded\n"
    assert (saddle / "out.con").read_text(encoding="utf-8") == "recorded-saddle\n"
    assert not (tmp_path / "saddle" / "out.con").exists()
    assert (fresh / "saddle" / "out.con").read_text(encoding="utf-8") == "wrote"
