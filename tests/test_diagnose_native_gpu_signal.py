"""The kept GPU trace rewrites the cell spelling stored in the command."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "optbench" / "engines" / "recorded" / "vendor" / "scripts" / "diagnose_native_gpu_signal.py"


def _tools(tmp_path: Path) -> tuple[Path, Path]:
    program = tmp_path / "gprn"
    program.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args = sys.argv\n"
        "if '--reactant' in args:\n"
        "    destination = args[args.index('--reactant') + 1]\n"
        "    open(destination, 'w', encoding='utf-8').write('wrote')\n",
        encoding="utf-8",
    )
    program.chmod(0o755)
    debugger = tmp_path / "debugger"
    debugger.write_text(
        "#!/bin/sh\n"
        "while [ \"$1\" != \"--args\" ]; do shift; done\n"
        "shift\n"
        "exec \"$@\"\n",
        encoding="utf-8",
    )
    debugger.chmod(0o755)
    return program, debugger


def _record(band: Path, program: Path, reactant: Path) -> None:
    stored = [
        str(program),
        "--reactant",
        str(reactant),
        "--mlflow-store",
        str(band.parent.parent.parent / "mlruns"),
        "--mlflow-experiment",
        "board",
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")


def _run(
    tmp_path: Path, argv: str, output: str, debugger: Path
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [
            sys.executable,
            "-I",
            str(SCRIPT),
            "--argv",
            argv,
            "--output",
            output,
            "--debugger",
            str(debugger),
        ],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=False,
    )


def test_a_parent_step_lands_in_the_fresh_cell(tmp_path: Path):
    """A reference that contains .. must not write the recorded cell."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    _record(band, program, reactant)
    done = _run(
        tmp_path,
        "campaign/../campaign/baker/01_hcn/band/gprn.argv.json",
        str(tmp_path / "fresh"),
        debugger,
    )
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (tmp_path / "fresh" / "reactant.con").read_text(encoding="utf-8") == "wrote"


def test_a_relative_output_is_not_read_from_the_band(tmp_path: Path):
    """A relative output is the fresh cell, not a directory under the band."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    _record(band, program, reactant)
    done = _run(tmp_path, str(band / "gprn.argv.json"), "trace-rel", debugger)
    assert done.returncode == 0, done.stderr
    assert (tmp_path / "trace-rel" / "reactant.con").read_text(encoding="utf-8") == "wrote"
    assert not (tmp_path / "trace-rel" / "band" / "trace-rel" / "reactant.con").exists()
    assert reactant.read_text(encoding="utf-8") == "reactant\n"


def test_a_link_below_the_output_root_lands_in_the_fresh_cell(tmp_path: Path):
    """A link the case runner kept must not receive the trace."""
    tmp_path = tmp_path.resolve()
    band = tmp_path / "real-baker" / "01_hcn" / "band"
    band.mkdir(parents=True)
    output_root = tmp_path / "output"
    output_root.mkdir()
    (output_root / "baker").symlink_to(tmp_path / "real-baker")
    logical = output_root / "baker" / "01_hcn"
    reactant = logical / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    _record(logical / "band", program, reactant)
    done = _run(
        tmp_path,
        str(logical / "band" / "gprn.argv.json"),
        str(tmp_path / "fresh"),
        debugger,
    )
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (tmp_path / "fresh" / "reactant.con").read_text(encoding="utf-8") == "wrote"


def test_a_longer_sibling_of_the_cell_is_not_rewritten(tmp_path: Path):
    """The cell prefix must not consume a longer directory name."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    sibling = tmp_path / "campaign" / "baker" / "01_hcn_extra" / "reactant.con"
    sibling.parent.mkdir(parents=True)
    program, debugger = _tools(tmp_path)
    _record(band, program, sibling)
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(tmp_path / "fresh"), debugger)
    assert done.returncode == 0, done.stderr
    assert sibling.read_text(encoding="utf-8") == "wrote"
    assert not (tmp_path / "fresh_extra" / "reactant.con").exists()
    command = json.loads(
        (tmp_path / "fresh" / "inputs.json").read_text(encoding="utf-8")
    )["command"]
    assert command[command.index("--reactant") + 1] == str(sibling)


def test_a_relative_longer_sibling_is_not_rewritten(tmp_path: Path):
    """A cell spelling of .. must not consume a sibling that climbs further."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    sibling = "../../01_hcn_extra/reactant.con"
    program, debugger = _tools(tmp_path)
    stored = [
        str(program),
        "--reactant",
        "../reactant.con",
        "--side=" + sibling,
        sibling,
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(tmp_path / "fresh"), debugger)
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (tmp_path / "fresh" / "reactant.con").read_text(encoding="utf-8") == "wrote"
    command = json.loads(
        (tmp_path / "fresh" / "inputs.json").read_text(encoding="utf-8")
    )["command"]
    assert command[command.index("--reactant") + 1] == str(tmp_path / "fresh" / "reactant.con")
    assert ("--side=" + sibling) in command
    assert sibling in command
