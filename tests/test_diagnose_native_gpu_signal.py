"""The kept GPU trace rewrites the cell spelling stored in the command."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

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
    named = str(tmp_path / "campaign" / "baker" / "01_hcn_extra" / "reactant.con")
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
    assert ("--side=" + named) in command
    assert named in command


def test_a_relative_stored_word_is_read_from_the_band(tmp_path: Path):
    """A relative word is read from the band, also when it leaves the cell."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    stored = [
        str(program),
        "--reactant",
        "../reactant.con",
        "--mlflow-store",
        "../../mlruns",
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    done = _run(
        tmp_path,
        str(band / "gprn.argv.json"),
        str(tmp_path / "fresh"),
        debugger,
    )
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    fresh = tmp_path / "fresh" / "reactant.con"
    assert fresh.read_text(encoding="utf-8") == "wrote"
    command = json.loads(
        (tmp_path / "fresh" / "inputs.json").read_text(encoding="utf-8")
    )["command"]
    assert command[command.index("--reactant") + 1] == str(fresh)
    assert command[command.index("--mlflow-store") + 1] == str(cell.parent / "mlruns")


def test_a_flag_value_rewrites_its_value_only(tmp_path: Path):
    """A --flag=value word is rewritten on its value, not on a longer sibling."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    product = cell / "product.con"
    product.write_text("product\n", encoding="utf-8")
    sibling = tmp_path / "campaign" / "baker" / "01_hcn_extra" / "reactant.con"
    sibling.parent.mkdir(parents=True)
    sibling.write_text("sibling\n", encoding="utf-8")
    _ignored, debugger = _tools(tmp_path)
    program = tmp_path / "gprn"
    program.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "for word in sys.argv[1:]:\n"
        "    if not word.startswith('--reactant=') and not word.startswith('--product='):\n"
        "        continue\n"
        "    destination = word.split('=', 1)[1]\n"
        "    open(destination, 'w', encoding='utf-8').write('wrote')\n",
        encoding="utf-8",
    )
    program.chmod(0o755)
    stored = [
        str(program),
        "--reactant=" + str(sibling),
        "--product=" + str(product),
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    done = _run(
        tmp_path,
        str(band / "gprn.argv.json"),
        str(tmp_path / "fresh"),
        debugger,
    )
    assert done.returncode == 0, done.stderr
    assert product.read_text(encoding="utf-8") == "product\n"
    fresh = tmp_path / "fresh" / "product.con"
    assert fresh.read_text(encoding="utf-8") == "wrote"
    assert sibling.read_text(encoding="utf-8") == "wrote"
    command = json.loads(
        (tmp_path / "fresh" / "inputs.json").read_text(encoding="utf-8")
    )["command"]
    assert "--reactant=" + str(sibling) in command
    assert "--product=" + str(fresh) in command


def test_a_relative_sibling_keeps_the_file_it_named(tmp_path: Path):
    """A relative path out of the cell must not follow the fresh band."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    sibling = tmp_path / "campaign" / "baker" / "01_hcn_extra" / "reactant.con"
    sibling.parent.mkdir(parents=True)
    sibling.write_text("sibling\n", encoding="utf-8")
    _ignored, debugger = _tools(tmp_path)
    program = tmp_path / "gprn"
    program.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "for word in sys.argv[1:]:\n"
        "    if word.startswith(('--reactant=', '--output=')):\n"
        "        open(word.split('=', 1)[1], 'w', encoding='utf-8').write('wrote')\n",
        encoding="utf-8",
    )
    program.chmod(0o755)
    stored = [
        str(program),
        "--reactant=../reactant.con",
        "--output=../../01_hcn_extra/reactant.con",
        "--mlflow-experiment",
        "board",
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"
    assert sibling.read_text(encoding="utf-8") == "wrote"
    assert not (tmp_path / "01_hcn_extra").exists()
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert f"--reactant={fresh / 'reactant.con'}" in command
    assert f"--output={sibling}" in command
    assert command[command.index("--mlflow-experiment") + 1] == "board"


def test_a_linked_band_directory_lands_in_the_fresh_cell(tmp_path: Path):
    """A band directory that is itself a link stays inside its cell."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    cell.mkdir(parents=True)
    target = tmp_path / "elsewhere" / "band"
    target.mkdir(parents=True)
    band = cell / "band"
    band.symlink_to(target)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    program.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args = sys.argv\n"
        "for flag in ('--reactant', '--output'):\n"
        "    if flag not in args:\n"
        "        continue\n"
        "    destination = args[args.index(flag) + 1]\n"
        "    open(destination, 'w', encoding='utf-8').write('wrote')\n",
        encoding="utf-8",
    )
    stored = [
        str(program),
        "--reactant",
        "../reactant.con",
        "--output",
        str(band / "band.con"),
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"
    assert (fresh / "band" / "band.con").read_text(encoding="utf-8") == "wrote"
    assert not (target / "band.con").exists()
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert command[command.index("--reactant") + 1] == str(fresh / "reactant.con")
    assert command[command.index("--output") + 1] == str(fresh / "band" / "band.con")


def test_a_parent_step_inside_the_band_lands_in_the_fresh_cell(tmp_path: Path):
    """01_hcn/band/<dir>/../band.con names the file in the fresh band."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    (band / "extra").mkdir(parents=True)
    program, debugger = _tools(tmp_path)
    stored_path = str(band / "extra" / ".." / "band.con")
    assert stored_path.endswith("01_hcn/band/extra/../band.con")
    stored = [str(program), "--reactant", stored_path]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert (fresh / "band" / "band.con").read_text(encoding="utf-8") == "wrote"
    assert not (band / "band.con").exists()
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert command[command.index("--reactant") + 1] == str(fresh / "band" / "band.con")


@pytest.mark.parametrize("shortcut", ["keep/band", "hcn"])
def test_a_shortcut_to_the_band_lands_in_the_fresh_cell(tmp_path: Path, shortcut: str):
    """The stored command names the cell, not the place of a link to its band."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    link = tmp_path / shortcut
    link.parent.mkdir(exist_ok=True)
    link.symlink_to(band)
    program, debugger = _tools(tmp_path)
    _record(band, program, reactant)
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(link / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert command[0] == str(program)


def test_the_target_of_a_linked_band_is_not_written(tmp_path: Path):
    """The target names the band too, in the reference and in a stored word."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    cell.mkdir(parents=True)
    target = tmp_path / "scratch" / "run"
    target.mkdir(parents=True)
    recorded = target / "band.con"
    recorded.write_text("recorded\n", encoding="utf-8")
    (cell / "band").symlink_to(target)
    program, debugger = _tools(tmp_path)
    stored = [str(program), "--reactant", str(recorded), "--product=" + str(cell / "product.con")]
    (target / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(cell / "band", "gprn.argv.json", str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert recorded.read_text(encoding="utf-8") == "recorded\n"
    assert (fresh / "band" / "band.con").read_text(encoding="utf-8") == "wrote"
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert f"--product={fresh / 'product.con'}" in command


def test_a_stored_shortcut_to_the_band_is_not_written(tmp_path: Path):
    """A stored shortcut names the recorded band and must not receive the trace."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    recorded = band / "band.con"
    recorded.write_text("recorded\n", encoding="utf-8")
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    link = tmp_path / "keep" / "band"
    link.parent.mkdir()
    link.symlink_to(band)
    program, debugger = _tools(tmp_path)
    program.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "args = sys.argv\n"
        "for flag in ('--output', '--reactant'):\n"
        "    if flag not in args:\n"
        "        continue\n"
        "    open(args[args.index(flag) + 1], 'w', encoding='utf-8').write('wrote')\n",
        encoding="utf-8",
    )
    stored = [str(program), "--output", str(link / "band.con"), "--reactant", str(reactant)]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert recorded.read_text(encoding="utf-8") == "recorded\n"
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (fresh / "band" / "band.con").read_text(encoding="utf-8") == "wrote"
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert command[command.index("--output") + 1] == str(fresh / "band" / "band.con")
    assert command[command.index("--reactant") + 1] == str(fresh / "reactant.con")


@pytest.mark.parametrize("reference", ["recorded", "shortcut"])
def test_a_shortcut_stored_in_the_command_is_not_written(tmp_path: Path, reference: str):
    """An absolute path through a link of another name still writes the fresh band."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    recorded = band / "band.con"
    recorded.write_text("recorded\n", encoding="utf-8")
    shortcut = tmp_path / "hcn"
    shortcut.symlink_to(band)
    sibling = tmp_path / "hcn_extra" / "band.con"
    sibling.parent.mkdir()
    program, debugger = _tools(tmp_path)
    stored = [
        str(program),
        "--reactant",
        str(shortcut / "band.con"),
        "--product=" + str(cell / "product.con"),
        "--side",
        str(sibling),
    ]
    (band / "gprn.argv.json").write_text(json.dumps(stored), encoding="utf-8")
    argv_path = band / "gprn.argv.json"
    if reference == "shortcut":
        argv_path = shortcut / "gprn.argv.json"
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(argv_path), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert recorded.read_text(encoding="utf-8") == "recorded\n"
    assert (fresh / "band" / "band.con").read_text(encoding="utf-8") == "wrote"
    command = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert command[command.index("--reactant") + 1] == str(fresh / "band" / "band.con")
    assert f"--product={fresh / 'product.con'}" in command
    assert command[command.index("--side") + 1] == str(sibling)


@pytest.mark.parametrize(
    ("stored", "landed"),
    [
        ("../../../../hcn/out.con", "band/out.con"),
        ("{root}/final/out.con", "saddle/out.con"),
        ("{root}/tight/out.con", "saddle/out.con"),
        ("../band/../saddle/out.con", "saddle/out.con"),
        ("../band/../out.con", "out.con"),
    ],
)
def test_a_stored_link_into_the_cell_is_not_written(tmp_path: Path, stored: str, landed: str):
    """A link to the band, the saddle or a file of the cell keeps the record."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    tight = tmp_path / "tight"
    tight.mkdir()
    (cell / "saddle").symlink_to(tight)
    (cell / "out.con").symlink_to(tmp_path / "kept.con")
    (tmp_path / "hcn").symlink_to(band)
    (tmp_path / "final").symlink_to(cell / "saddle")
    records = [band / "out.con", tight / "out.con", tmp_path / "kept.con"]
    for record in records:
        record.write_text("recorded\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    command = [str(program), "--reactant", stored.format(root=tmp_path)]
    (band / "gprn.argv.json").write_text(json.dumps(command), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert [record.read_text(encoding="utf-8") for record in records] == ["recorded\n"] * 3
    assert (fresh / landed).read_text(encoding="utf-8") == "wrote"

def _writing_program(path: Path) -> None:
    path.write_text(
        "#!/usr/bin/env python3\n"
        "import sys\n"
        "from pathlib import Path\n"
        "args = sys.argv\n"
        "for flag in ('--output', '--reactant'):\n"
        "    if flag not in args:\n"
        "        continue\n"
        "    destination = Path(args[args.index(flag) + 1])\n"
        "    destination.parent.mkdir(parents=True, exist_ok=True)\n"
        "    destination.write_text('wrote', encoding='utf-8')\n",
        encoding="utf-8",
    )
    path.chmod(0o755)


@pytest.mark.parametrize(
    ("stored", "landed"),
    [
        ("{root}/latest.con", "band/out.con"),
        ("{root}/imgs/out.con", "band/images/out.con"),
        ("../../../../ext/latest.con", "band/out.con"),
        ("{root}/saddle.con", "saddle/out.con"),
    ],
)
def test_a_link_to_a_recorded_file_is_not_written(tmp_path: Path, stored: str, landed: str):
    """A link to one recorded file, or to a directory inside the band, keeps the record."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    (band / "images").mkdir()
    (cell / "saddle").mkdir()
    records = [band / "out.con", band / "images" / "out.con", cell / "saddle" / "out.con"]
    for record in records:
        record.write_text("recorded\n", encoding="utf-8")
    (tmp_path / "latest.con").symlink_to(band / "out.con")
    (tmp_path / "imgs").symlink_to(band / "images")
    (tmp_path / "saddle.con").symlink_to(cell / "saddle" / "out.con")
    external = tmp_path / "ext"
    external.mkdir()
    (external / "latest.con").symlink_to(band / "out.con")
    program, debugger = _tools(tmp_path)
    _writing_program(program)
    command = [
        str(program),
        "--reactant",
        stored.format(root=tmp_path),
        "--mlflow-experiment",
        "board",
    ]
    (band / "gprn.argv.json").write_text(json.dumps(command), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(band / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert [record.read_text(encoding="utf-8") for record in records] == ["recorded\n"] * 3
    assert (fresh / landed).read_text(encoding="utf-8") == "wrote"
    traced = json.loads((fresh / "inputs.json").read_text(encoding="utf-8"))["command"]
    assert traced[traced.index("--mlflow-experiment") + 1] == "board"


def test_a_shortcut_reference_keeps_the_real_cell(tmp_path: Path):
    """The plain cell wins when the reference is a shortcut and the command names both."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    band = cell / "band"
    band.mkdir(parents=True)
    recorded = band / "out.con"
    recorded.write_text("recorded\n", encoding="utf-8")
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    link = tmp_path / "keep" / "band"
    link.parent.mkdir()
    link.symlink_to(band)
    program, debugger = _tools(tmp_path)
    _writing_program(program)
    command = [
        str(program),
        "--output",
        str(link / "out.con"),
        "--reactant",
        str(reactant),
    ]
    (band / "gprn.argv.json").write_text(json.dumps(command), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(link / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert recorded.read_text(encoding="utf-8") == "recorded\n"
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (fresh / "band" / "out.con").read_text(encoding="utf-8") == "wrote"
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"


def test_a_linked_band_named_band_keeps_the_cell(tmp_path: Path):
    """A band that is a link still names its cell when the target is also called band."""
    tmp_path = tmp_path.resolve()
    cell = tmp_path / "campaign" / "baker" / "01_hcn"
    cell.mkdir(parents=True)
    target = tmp_path / "scratch" / "band"
    target.mkdir(parents=True)
    recorded = target / "out.con"
    recorded.write_text("recorded\n", encoding="utf-8")
    (cell / "band").symlink_to(target)
    reactant = cell / "reactant.con"
    reactant.write_text("reactant\n", encoding="utf-8")
    program, debugger = _tools(tmp_path)
    _writing_program(program)
    command = [
        str(program),
        "--output",
        str(target / "out.con"),
        "--reactant",
        str(reactant),
    ]
    (target / "gprn.argv.json").write_text(json.dumps(command), encoding="utf-8")
    fresh = tmp_path / "fresh"
    done = _run(tmp_path, str(cell / "band" / "gprn.argv.json"), str(fresh), debugger)
    assert done.returncode == 0, done.stderr
    assert recorded.read_text(encoding="utf-8") == "recorded\n"
    assert reactant.read_text(encoding="utf-8") == "reactant\n"
    assert (fresh / "band" / "out.con").read_text(encoding="utf-8") == "wrote"
    assert (fresh / "reactant.con").read_text(encoding="utf-8") == "wrote"
