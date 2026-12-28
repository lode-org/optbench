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


def _files_named(trail: list[Path]) -> list[Path]:
    """Return each link to a file among the hops to a path, and then the file itself."""
    *left, end = trail
    return [*(hop for hop in left if hop.is_symlink() and not hop.is_dir()), end]


def _case_record(cell: Path) -> dict | None:
    """Return the case that run_native_case.py stored in this cell."""
    path = cell / "result.json"
    if path.is_symlink() or not path.is_file():
        return None
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, ValueError):
        return None
    case = record.get("case") if isinstance(record, dict) else None
    if not isinstance(case, dict):
        return None
    if not isinstance(case.get("set"), str) or not isinstance(case.get("label"), str):
        return None
    return case


def recorded_band(argv: list[str], reference: Path) -> Path:
    """Return the band or saddle directory of the cell where the command ran.

    That directory can be a link, and so can the way to it, so several places can hold it.
    The case record that the native runner stored comes first.
    That record names the set and the label of the case.
    A cell in <set>/<label> comes before another cell that holds a case record.
    A cell that holds a case record stays when a stage is gone.
    Then comes a cell that holds both stages.
    The links alone do not tell a cell from a scratch target or an outside shortcut.
    Otherwise the files in the command decide.
    The command names a file beside the stages, a real file before a name.
    A link to a file counts where the command names it.
    Such a place on the way of the reference comes before one that only the command names.
    Between cells with a case record that way does not count, and the label breaks a tie.
    There a file in a stage that only one of them holds counts like a file beside it.
    A stage that is a link still holds that file.
    A name that is not there does that only beside a file or a linked stage.
    The folders in the command come next, then what else exists, then files of its own.
    A path with a parent step counts only when it opens a real file.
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

    def complete(cell: Path) -> bool:
        return all(os.path.exists(cell / stage) for stage in stages)

    def placed(cell: Path) -> bool:
        """Tell whether the stored case names this folder, <campaign>/<set>/<label>."""
        case = _case_record(cell)
        if case is None:
            return False
        return any(path.name == case["label"] and path.parent.name == case["set"]
                   for path in (cell, cell.resolve()))

    def carries_label(cell: Path) -> bool:
        """Tell whether the folder name, or the resolved name, is the stored label."""
        case = _case_record(cell)
        if case is None or not case["label"]:
            return False
        return any(path.name == case["label"] for path in (cell, cell.resolve()))

    def with_result(cell: Path) -> bool:
        return _case_record(cell) is not None

    def beside(files: list[Path], cell: Path) -> tuple[int, int]:
        """Score a file that a word names beside the stages, alone and with where a link leads.

        A real file scores 3 and a name 1.
        """
        found = [path.parent for path in files
                 if path.parent in cells and path.name not in skipped]
        real = files[-1].is_file()
        if found[:1] != [cell]:
            return 0, 2 * (real and cell in found)
        if not real:
            return 1, 1
        # A link to a file of another cell says less, unless it joins the way of the reference.
        others = set(found) - {cell}
        joins = cell not in on_way and bool(others & on_way)
        score = 3 + joins - bool(others - on_way)
        return score, score

    def in_own_stage(trail: list[Path], cell: Path) -> bool:
        """Tell whether a word opens a file in a stage that no other cell leads to.

        The stage can be a link, so the file is found by the directory that the stage leads to.
        A link to a file or a folder in that directory counts where it lies.
        A linked folder does not count for a file that lies in a stage of another cell.
        A shortcut to the whole cell is the same cell, so it takes no stage from it.
        """
        real = os.path.realpath(cell)
        others = [other for other in cells if os.path.realpath(other) != real]
        shared = {os.path.realpath(other / stage) for other in others for stage in stages}
        own = {os.path.realpath(cell / stage) for stage in stages} - shared
        taken = any(trail[-1].is_relative_to(root) for root in shared)
        entered = _files_named(trail) if taken else [*filter(Path.is_symlink, trail), trail[-1]]
        return trail[-1].is_file() and any(
            path != Path(root) and path.is_relative_to(root) for path in entered for root in own)

    def rank(place: Path) -> tuple[int, ...]:
        """Return what speaks for a place, the strongest point first."""
        cell = place.parent
        trails = [_hops(_stored_path(body, place)) for body in bodies]
        counted = [trail for body, trail in zip(bodies, trails, strict=True)
                   if trail[-1].is_file() or ".." not in Path(body).parts]
        words = map(_files_named, counted)
        alone, score = map(max, zip((0, 0), *(beside(files, cell) for files in words)))
        own = any(path.is_file() and not path.is_symlink() and path.name not in skipped
                  for path in cell.iterdir())
        linked = any(os.path.islink(cell / stage) for stage in stages)
        counted_place = cell in on_way or with_result(cell)
        near = alone if counted_place and (alone > 1 or own or linked) else 0
        if with_result(cell) and any(in_own_stage(trail, cell) for trail in counted):
            near = max(near, 2)
        # A renamed cell lost its label, so a file or a name comes before the label.
        return (min(near, 2), carries_label(cell), near, score,
                sum(os.path.isdir(trail[-1].parent) for trail in counted),
                sum(os.path.exists(trail[-1]) for trail in counted),
                own, not cell.is_symlink())

    spelled = holding(Path.cwd() / reference)
    named = [place for body in bodies if os.path.isabs(body) for place in holding(Path(body))]
    order = [place for place in spelled if place in named] + spelled + named
    on_way = {place.parent for place in spelled}
    for holds in (placed, with_result):
        order = [place for place in order if holds(place.parent)] or order
    if any(with_result(place.parent) for place in order):
        # The reference can lead through the stages of another case.
        on_way = set()
    else:
        order = [place for place in order if complete(place.parent)] or order
    cells = {place.parent for place in order}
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


def _stages_on_the_way(link: Path) -> list[Path]:
    """Return the stages of each cell with a case record that the way of a link passes."""
    holders = [folder for hop in _hops(link) for folder in hop.parents if _case_record(folder)]
    return [(folder / stage).resolve() for folder in holders for stage in ("band", "saddle")]


def _stage_links(recorded_cwd: Path) -> tuple[list[tuple[Path, Path]], dict[Path, list[Path]]]:
    """Return the linked folders and the linked files in the band and the saddle.

    Each folder comes with the directory it leads to. The files are listed by the file behind them.
    A folder below a linked folder can be a link too. Each such directory is read once.
    A link that leads to the cell or a stage, or above one of them, is not such a folder.
    Neither is a link into a stage of another cell with a case record.
    A link to a file that is not there yet counts. A device or a circle of links does not.
    The stage where the command ran comes first, and names come in their own order.
    """
    cell = recorded_cwd.parent
    waiting = [recorded_cwd, cell / "band", cell / "saddle"]
    homes = [path.resolve() for path in (cell, *waiting)]
    read, folders, files = set(), [], {}
    for top in waiting:
        if top.resolve() in read:
            continue
        read.add(top.resolve())
        for directory, names, rest in os.walk(top):
            if _case_record(Path(directory)):
                names.clear()
                continue
            names.sort()
            for link in filter(Path.is_symlink, [Path(directory) / name for name in names]):
                target = link.resolve()
                if not (any(home.is_relative_to(target) for home in homes)
                        or any(map(target.is_relative_to, _stages_on_the_way(link)))):
                    folders.append((link, target))
                    waiting.append(link)
            for link in filter(Path.is_symlink, [Path(directory) / name for name in sorted(rest)]):
                target = Path(os.path.realpath(link))
                if target.is_file() or not os.path.lexists(target):
                    files.setdefault(target, []).append(link)
    return folders, files


def _below_folders(path: Path, cell: Path, folders: list[tuple[Path, Path]]) -> list[Path]:
    """Return the places in the cell that linked folders give to a path, without other cases."""
    places = []
    for link, target in folders:
        way = [step for step in (path, *path.parents) if step.is_relative_to(target)]
        if way and not any(map(_case_record, way)):
            places.append(link.relative_to(cell) / path.relative_to(target))
    return places


def _leave_record(word: str, recorded_cwd: Path, output: Path, folders: list[tuple[Path, Path]],
                  linked_files: dict[Path, list[Path]]) -> str:
    """Move a path that opens a recorded file to the same place below output.

    A link to one recorded file, or to a directory inside the band, names no cell.
    The deepest recorded directory gives the place.
    A file below a linked folder in a stage counts where that link lies, after the file itself.
    The link to the stage itself does not count that way.
    The target of a linked folder comes next. A link to a file in it keeps its own name there.
    The target of a linked file comes last, and goes where that link goes.
    The shortest path from the cell gives the place.
    The program stays, and so does a file of another cell with a case record.
    """
    flag, body = _split_word(word)
    opened = Path(os.path.realpath(body))
    if not os.path.isabs(body) or opened.is_relative_to(os.path.realpath(output)):
        return word
    cell = recorded_cwd.parent
    stages = (recorded_cwd, cell / "band", cell / "saddle")
    trail = _hops(Path(body))
    files, linked = _files_named(trail), []
    for hop in filter(Path.is_symlink, reversed(trail[:-1])):
        real = os.path.realpath(hop)
        below = [path.relative_to(real) for path in files + linked if path.is_relative_to(real)]
        linked = [*(hop / path for path in below[:1]), *linked]
    named = [*((path, (*stages, cell)) for path in files), *((path, stages) for path in linked)]
    for path, places in named:
        found = []
        for place in places:
            target = os.path.realpath(place)
            if path.is_relative_to(target):
                fresh = output / place.relative_to(cell) / path.relative_to(target)
                found.append((len(target), str(fresh)))
        if found:
            return flag + max(found, key=lambda item: item[0])[1]
    if Path(body).name in ("gprn", "gprd"):
        return word
    own = opened
    if os.path.islink(body) and not os.path.isdir(body) and not os.path.islink(opened):
        # The cell spells a link in a linked folder by its own name, so its target comes second.
        # A path that is still a link is part of a circle, and nothing can open it.
        own = Path(os.path.realpath(Path(body).parent)) / Path(body).name
    for path in (own, opened):
        below = _below_folders(path, cell, folders)
        if below:
            return flag + str(output / min(below, key=lambda place: len(place.parts)))
    below = []
    for link in linked_files.get(opened, []):
        if not any(map(opened.is_relative_to, _stages_on_the_way(link))):
            # Another linked folder can give the same link a shorter path.
            real = Path(os.path.realpath(link.parent)) / link.name
            below += [link.relative_to(cell), *_below_folders(real, cell, folders)]
    if below and not any(map(_case_record, opened.parents)):
        return flag + str(output / min(below, key=lambda place: len(place.parts)))
    return word


def replay_command(argv: list[str], recorded_cwd: Path, output: Path) -> list[str]:
    """Rewrite the stored command so that it writes below output.

    A word that names the target of a linked directory names the cell too.
    A shortcut link to the band or the saddle is written as that directory
    first, because a band command stores paths in both.
    A path that still opens a recorded file is moved last.
    """
    cell = recorded_cwd.parent
    folders, linked_files = _stage_links(recorded_cwd)
    for target, stage in _stages(recorded_cwd).items():
        spellings = cell_spellings(argv, target, recorded_cwd)
        argv = [replace_cell(word, spellings, str(stage), recorded_cwd) for word in argv]
    spellings = cell_spellings(argv, cell, recorded_cwd)
    argv = [replace_cell(word, spellings, str(output), recorded_cwd) for word in argv]
    return [_leave_record(word, recorded_cwd, output, folders, linked_files) for word in argv]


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
