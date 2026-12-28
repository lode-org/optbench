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


def _split_word(word: str) -> tuple[str, str]:
    """Split a stored word into its flag, if it has one, and its path."""
    if not isinstance(word, str):
        return "", ""
    if not word.startswith("-"):
        return "", word
    flag, equals, body = word.partition("=")
    return flag + equals, body


def _hops(path: Path) -> list[Path]:
    """Return each place left on the way to path by a link or "..", and then the real path."""
    here, parts, left = Path("/"), list(reversed(path.parts)), []
    while parts:
        part = parts.pop()
        if part == "..":
            left.append(here)
            here = here.parent
            continue
        here /= part
        if os.path.islink(here) and len(left) < 99:
            left.append(here)
            parts += reversed(here.readlink().parts)
            here = here.parent
    return [*left, here]


def recorded_band(argv: list[str], reference: Path) -> Path:
    """Return the band or saddle directory of the cell where the command ran.

    That directory can be a link, and so can the way to it, so several places can hold it.
    The cell holds both stages, and the folders in the command exist as seen from there.
    The command also names a file beside the stages, first of all one that is there.
    Such a place on the way of the reference comes before one that only the command names.
    What else exists as seen from a place comes next, then files of its own.
    A shortcut to a whole cell comes last, and otherwise the reference decides.
    """
    stages = ("band", "saddle")
    skipped = (*stages, "gprn", "gprd")
    ran_in = {os.path.realpath(reference.parent), os.path.dirname(os.path.realpath(reference))}
    bodies = [body for body in (_split_word(word)[1] for word in argv) if body]

    def holding(path: Path) -> list[Path]:
        """Return the stages of the run nearest to each place on the way to path."""
        found = []
        for hop in _hops(path):
            way = [hop, *hop.parents]
            around = ([folder / stage for stage in stages
                       if os.path.realpath(folder / stage) in ran_in] for folder in way)
            found += sorted(next(filter(None, around), []), key=lambda place: place not in way)
        return found

    def rank(place: Path) -> tuple[int, ...]:
        """Return what speaks for a place, the strongest point first."""
        cell = place.parent
        opened = [_hops(_stored_path(body, place))[-1] for body in bodies]
        # A step out of a stage leads to the cell of any place, so there only a real file counts.
        beside = max((1 + path.is_file() for body, path in zip(bodies, opened)
                      if path.parent == cell and path.name not in skipped
                      and (path.is_file() or ".." not in Path(body).parts)), default=0)
        files = any(path.is_file() and not path.is_symlink() and path.name not in skipped
                    for path in cell.iterdir())
        return (all(os.path.exists(cell / stage) for stage in stages),
                sum(os.path.isdir(path.parent) for path in opened),
                beside if place in spelled else 0, beside,
                sum(map(os.path.exists, opened)), files, not cell.is_symlink())

    spelled = holding(Path.cwd() / reference)
    named = [place for body in bodies if os.path.isabs(body) for place in holding(Path(body))]
    order = [place for place in spelled if place in named] + spelled + named
    return max(dict.fromkeys(order), key=rank, default=reference.resolve().parent)


def _stages(recorded_cwd: Path) -> dict[Path, Path]:
    """Return the band and the saddle of the cell by the directory that each one leads to.

    Both names can lead to one directory. The name where the command ran wins.
    """
    cell = recorded_cwd.parent
    return {path.resolve(): path for path in (cell / "band", cell / "saddle", recorded_cwd)}


def _stored_path(text: str, recorded_cwd: Path) -> Path:
    """Follow a stored path from the directory where the command ran.

    A step out of a link leads to the directory that holds its target.
    A target in the band or the saddle is spelled there, so a step out of a stage that is
    itself a link leads to the cell.
    """
    stages = _stages(recorded_cwd)
    here = recorded_cwd
    for part in Path(text).parts:
        if part != "..":
            here = here / part
            continue
        if here.is_symlink():
            here = here.resolve()
            for target, stage in stages.items():
                if here.is_relative_to(target):
                    here = stage / here.relative_to(target)
                    break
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


def _leave_record(word: str, recorded_cwd: Path, output: Path) -> str:
    """Move a path that opens a recorded file to the same place below output.

    A link to one recorded file, or to a directory inside the band, names no cell.
    The deepest recorded directory gives the place.
    """
    flag, body = _split_word(word)
    opened = Path(os.path.realpath(body))
    if not os.path.isabs(body) or opened.is_relative_to(os.path.realpath(output)):
        return word
    cell = recorded_cwd.parent
    found = []
    for place in (recorded_cwd, cell / "band", cell / "saddle", cell):
        target = os.path.realpath(place)
        if opened.is_relative_to(target):
            fresh = output / place.relative_to(cell) / opened.relative_to(target)
            found.append((len(target), str(fresh)))
    return flag + max(found, key=lambda item: item[0])[1] if found else word


def replay_command(argv: list[str], recorded_cwd: Path, output: Path) -> list[str]:
    """Rewrite the stored command so that it writes below output.

    A word that names the target of a linked directory names the cell too.
    A shortcut link to the band or the saddle is written as that directory
    first, because a band command stores paths in both.
    A path that still opens a recorded file is moved last.
    """
    cell = recorded_cwd.parent
    for target, stage in _stages(recorded_cwd).items():
        spellings = cell_spellings(argv, target, recorded_cwd)
        argv = [replace_cell(word, spellings, str(stage), recorded_cwd) for word in argv]
    spellings = cell_spellings(argv, cell, recorded_cwd)
    argv = [replace_cell(word, spellings, str(output), recorded_cwd) for word in argv]
    return [_leave_record(word, recorded_cwd, output) for word in argv]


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
