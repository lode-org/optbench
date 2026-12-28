#!/usr/bin/env python3
"""Trace a recorded native GPU command while preserving its search artifacts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess


def _prefixes(word: str):
    """Yield each directory prefix stored in word, longest first."""
    text = word
    while text:
        yield text
        stripped = text.rstrip("/")
        cut = stripped.rfind("/")
        if cut <= 0:
            return
        text = stripped[:cut]


def recorded_band(argv: list[str], reference: Path) -> Path:
    """Return the band or saddle directory of the cell where the command ran.

    That directory can be a link, and so can the way to it.
    The cell is then the directory that the stored command names above it.
    A command that names no cell leaves the directory that the reference names.
    """
    stages = ("band", "saddle")
    ran_in = {os.path.realpath(reference.parent), os.path.dirname(os.path.realpath(reference))}
    named = []
    for word in argv:
        if not isinstance(word, str):
            continue
        body = word.split("=", 1)[-1] if word.startswith("-") else word
        if os.path.isabs(body):
            named += [Path(prefix).resolve() / stage for prefix in _prefixes(body)
                      for stage in stages
                      if os.path.realpath(os.path.join(prefix, stage)) in ran_in]
    spelled = Path(os.path.abspath(reference)).parent
    spelled = spelled.parent.resolve() / spelled.name
    if named:
        return spelled if spelled in named else named[0]
    if spelled.name in stages and os.path.realpath(spelled) in ran_in:
        return spelled
    return reference.resolve().parent


def _stored_path(text: str, recorded_cwd: Path) -> Path:
    """Follow a stored path from the directory where the command ran.

    A step out of that directory leads to its cell, also when it is a link.
    """
    here = recorded_cwd
    for part in Path(text).parts:
        if part != "..":
            here = here / part
        elif here != recorded_cwd and here.is_symlink():
            here = here.resolve().parent
        else:
            here = here.parent
    return here


def cell_spellings(argv: list[str], cell: Path, recorded_cwd: Path) -> list[str]:
    """Spellings of the cell that the recorded command actually stores.

    The case runner resolves the output root and then joins the set and the
    label. A link below that root stays in the stored text. A relative word
    is read from the directory where the recorded command ran.
    """
    found = []
    seen = set()
    for word in argv:
        if not isinstance(word, str) or not word:
            continue
        lead = ""
        body = word
        if word.startswith("-"):
            if "=" not in word:
                continue
            name, body = word.split("=", 1)
            lead = name + "="
            if not body:
                continue
        for prefix in _prefixes(body):
            if prefix in ("", ".", "/"):
                continue
            try:
                resolved = _stored_path(prefix, recorded_cwd).resolve()
            except (OSError, RuntimeError):
                continue
            if resolved == cell:
                spelling = lead + prefix
                if spelling not in seen:
                    seen.add(spelling)
                    found.append(spelling)
                break
    resolved_text = str(cell)
    if resolved_text not in seen and resolved_text not in ("", ".", "/"):
        found.append(resolved_text)
    found.sort(key=len, reverse=True)
    return found


def replace_cell(text: str, spellings: list[str], output: str, recorded_cwd: Path) -> str:
    """Replace one cell prefix. A longer sibling path is not a cell path.

    The replay runs in the fresh band. A relative path that leaves the cell
    becomes the absolute path it named from the recorded band.
    A parent step that stays inside the cell is collapsed first.
    """
    if not isinstance(text, str):
        return text
    for spelling in spellings:
        lead = ""
        body = spelling
        if spelling.startswith("-") and "=" in spelling:
            name, body = spelling.split("=", 1)
            lead = name + "="
        if text == spelling:
            return lead + output
        prefix = spelling + "/"
        if text.startswith(prefix):
            rest = text[len(prefix):].lstrip("/")
            # A leading ".." leaves the cell, as in ../../01_hcn_extra.
            # A step that stays inside is collapsed, as in band/obs/../out.con.
            normalized = os.path.normpath(rest) if rest else rest
            if normalized.split("/")[0] != "..":
                return lead + output + "/" + normalized
            if not Path(body).is_absolute():
                return lead + str(_stored_path(os.path.join(body, rest), recorded_cwd))
    return text


def replay_command(argv: list[str], recorded_cwd: Path, output: Path) -> list[str]:
    """Rewrite the stored command so that it writes below output.

    A word that names the target of a linked directory names the cell too.
    A shortcut link to the band or the saddle is written as that directory
    first, because a band command stores paths in both.
    """
    cell = recorded_cwd.parent
    # Both names can lead to one directory. The name where the command ran wins.
    stages = {path.resolve(): path for path in (cell / "band", cell / "saddle", recorded_cwd)}
    for target, stage in stages.items():
        spellings = cell_spellings(argv, target, recorded_cwd)
        argv = [replace_cell(word, spellings, str(stage), recorded_cwd) for word in argv]
    spellings = cell_spellings(argv, cell, recorded_cwd)
    return [replace_cell(word, spellings, str(output), recorded_cwd) for word in argv]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--argv", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--debugger", required=True)
    args = parser.parse_args()
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    command = json.loads(args.argv.read_text())
    start = next(i for i, value in enumerate(command) if Path(value).name in ("gprn", "gprd"))
    command = command[start:]
    command = replay_command(command, recorded_band(command, args.argv), args.output)
    # A linked band directory hides the cell once the reference is resolved.
    args.argv = args.argv.resolve()
    (args.output / "band").mkdir()
    (args.output / "saddle").mkdir()
    program = Path(command[0])
    (args.output / "inputs.json").write_text(json.dumps({
        "original_argv": str(args.argv), "command": command,
        "program_sha256": hashlib.file_digest(program.open("rb"), "sha256").hexdigest(),
        "job_id": os.environ.get("SLURM_JOB_ID")}, indent=2) + "\n")
    commands = args.output / "commands.gdb"
    commands.write_text("""set pagination off
set confirm off
set print frame-arguments none
run
thread apply all bt 24
info registers
info sharedlibrary
x/12i $pc-16
""")
    os.environ["DEBUGINFOD_URLS"] = ""
    with (args.output / "debugger.log").open("w") as log:
        result = subprocess.run([args.debugger, "-nx", "-nh", "--batch", "-x", str(commands),
                                 "--args", *command], cwd=args.output / "band",
                                stdout=log, stderr=subprocess.STDOUT, timeout=180)
    (args.output / "exit-status").write_text(str(result.returncode) + "\n")
    print(json.dumps({"output": str(args.output), "debugger_returncode": result.returncode}))


if __name__ == "__main__":
    main()
