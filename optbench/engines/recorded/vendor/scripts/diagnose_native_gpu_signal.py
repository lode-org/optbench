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
        # A shortcut and the plain band can both be named. The reference
        # spelling is the shortcut. Paths beside the plain band name its cell.
        if spelled in named and spelled.is_symlink():
            return _band_with_the_cell(named, spelled, argv)
        return spelled if spelled in named else named[0]
    if spelled.name in stages and os.path.realpath(spelled) in ran_in:
        return spelled
    return reference.resolve().parent


def _word_body(word: str) -> str | None:
    """The path stored in one command word, without its flag name."""
    if not isinstance(word, str) or not word:
        return None
    if word.startswith("-"):
        if "=" not in word:
            return None
        body = word.split("=", 1)[1]
        return body or None
    return word


def _lex_inside(path: Path, root: Path) -> bool:
    """True when path is root or a path under it, without following links."""
    try:
        path.relative_to(root)
    except ValueError:
        return False
    return True


def _paths_beside_band(band: Path, argv: list[str]) -> int:
    """Stored absolute paths that sit in the cell and not in the band."""
    cell = band.parent
    count = 0
    for word in argv:
        body = _word_body(word)
        if body is None or not os.path.isabs(body):
            continue
        path = Path(body)
        if _lex_inside(path, cell) and not _lex_inside(path, band):
            count += 1
    return count


def _band_with_the_cell(named: list[Path], spelled: Path, argv: list[str]) -> Path:
    """The spelling of this band whose cell holds the stored paths.

    A tie keeps the reference spelling. That is the linked band itself when
    every stored path sits inside the band.
    """
    try:
        target = spelled.resolve()
    except (OSError, RuntimeError):
        return spelled
    same: list[Path] = []
    seen: set[str] = set()
    for path in named:
        try:
            if path.resolve() != target:
                continue
        except (OSError, RuntimeError):
            continue
        key = str(path)
        if key in seen:
            continue
        seen.add(key)
        same.append(path)
    if len(same) <= 1:
        return spelled
    best = max(_paths_beside_band(path, argv) for path in same)
    tied = [path for path in same if _paths_beside_band(path, argv) == best]
    if spelled in tied:
        return spelled
    return tied[0]


def _lexical_path(text: str, recorded_cwd: Path) -> Path:
    """The names a stored path spells, with no link followed."""
    here = recorded_cwd
    for part in Path(text).parts:
        if part == "..":
            here = here.parent
        elif part not in ("", "."):
            here = here / part
    return here


def _spelled_in_record(here: Path, recorded_cwd: Path) -> Path:
    """Spell an outside path that leads into the record as that record.

    A shortcut can lead to a band or a saddle that is itself a link.
    The parent of that target is not the cell.
    The recorded spelling of the band or the saddle keeps the cell above it.
    """
    cell = recorded_cwd.parent
    if _lex_inside(here, cell):
        return here
    try:
        resolved = here.resolve()
    except (OSError, RuntimeError):
        return here
    pairs: list[tuple[Path, Path]] = []
    for root in (recorded_cwd, cell / "band", cell / "saddle", cell):
        try:
            pairs.append((root.resolve(), root))
        except (OSError, RuntimeError):
            continue
    pairs.sort(key=lambda item: len(item[0].parts), reverse=True)
    for real, root in pairs:
        try:
            relative = resolved.relative_to(real)
        except ValueError:
            continue
        if relative == Path("."):
            return root
        return root / relative
    return here


def _stored_path(text: str, recorded_cwd: Path) -> Path:
    """Follow a stored path from the directory where the command ran.

    A step out of that directory leads to its cell, also when it is a link.
    A step out of a linked band or saddle inside the cell keeps the names.
    A shortcut outside the cell is spelled as the record it leads into.
    A step out of any other shortcut outside the cell follows that shortcut.
    """
    here = recorded_cwd
    cell = recorded_cwd.parent
    for part in Path(text).parts:
        if part == "..":
            if here.is_symlink() and not _lex_inside(here, cell):
                try:
                    here = here.resolve().parent
                    continue
                except (OSError, RuntimeError):
                    pass
            here = here.parent
        elif part not in ("", "."):
            here = _spelled_in_record(here / part, recorded_cwd)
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


def relocate_interior(word: str, recorded_cwd: Path) -> str:
    """Spell a path that resolves inside the band, the saddle, or the cell.

    A link to one recorded file, or to a directory inside the band, has no
    prefix equal to those directories. Leaving that spelling writes the record.
    A word that already sits in the cell, including a bare experiment name,
    stays for the prefix rewrite.
    """
    if not isinstance(word, str) or not word:
        return word
    lead = ""
    body = word
    if word.startswith("-"):
        if "=" not in word:
            return word
        name, body = word.split("=", 1)
        lead = name + "="
        if not body:
            return word
    lexical = _lexical_path(body, recorded_cwd)
    try:
        resolved = _stored_path(body, recorded_cwd).resolve()
    except (OSError, RuntimeError):
        return word
    cell = recorded_cwd.parent
    pairs: list[tuple[Path, Path]] = []
    seen: set[Path] = set()
    for root in (recorded_cwd, cell / "band", cell / "saddle", cell):
        try:
            real = root.resolve()
        except (OSError, RuntimeError):
            continue
        if real in seen:
            continue
        seen.add(real)
        pairs.append((real, root))
    for _real, root in pairs:
        if _lex_inside(lexical, root):
            return word
    pairs.sort(key=lambda item: len(item[0].parts), reverse=True)
    for real, root in pairs:
        try:
            relative = resolved.relative_to(real)
        except ValueError:
            continue
        if relative == Path("."):
            return lead + str(root)
        return lead + str(root / relative)
    return word


def replay_command(argv: list[str], recorded_cwd: Path, output: Path) -> list[str]:
    """Rewrite the stored command so that it writes below output.

    A word that names the target of a linked directory names the cell too.
    A shortcut link to the band or the saddle is written as that directory
    first, because a band command stores paths in both.
    A link that resolves inside one of those directories is spelled there too.
    """
    cell = recorded_cwd.parent
    # Both names can lead to one directory. The name where the command ran wins.
    stages = {path.resolve(): path for path in (cell / "band", cell / "saddle", recorded_cwd)}
    for target, stage in stages.items():
        spellings = cell_spellings(argv, target, recorded_cwd)
        argv = [replace_cell(word, spellings, str(stage), recorded_cwd) for word in argv]
    argv = [relocate_interior(word, recorded_cwd) for word in argv]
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
