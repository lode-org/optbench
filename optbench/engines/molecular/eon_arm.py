"""eOn climbing-image NEB and eOn dimer through ``run_eon_cell.config_text``.

The adapter writes ``convergence_metric = norm``, the 3N force norm.
The protocol stop is the maximum force on one atom, which eOn calls
``max_atom``. This module replaces that line.
It also writes the spring, the energy-weighted bounds,
``climbing_image_converged_only`` and ``max_move``, which ``config_text``
does not set.
The client runs serially on one CPU and writes its movies, so a cell the
wall kills is scored on the last image it reached.
"""

from __future__ import annotations

import fcntl
import io
import os
import re
import subprocess
import sys
import tempfile
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np

from optbench.engines.molecular.arms import _failed, _finish
from optbench.engines.molecular.protocol import (
    FMAX_EV_A,
    START_DISPLACEMENT_A,
    WALL_S,
    CountingCalculator,
    midpoint,
)
from optbench.engines.molecular.subprocess_budget import run_bounded, thread_env

EON_IMAGES = 18
EON_MAX_ITERATIONS = 100000
# Spring, max_move and the energy-weighted bounds are the numbers in
# umaRuns/config/eon_classical_0_5_0.yaml. The two booleans below are
# written true, as umaRuns/workflow/scripts/eon_classical.py writes them.
# The protocol force replaces that file's 0.0514221 eV/A.
EON_SPRING_EV_A2 = 5.0
EON_SPRING_MIN = 0.5
EON_SPRING_MAX = 5.0
EON_MAX_MOVE_A = 0.1
# eOn 3.9.0 uses these two values when the file leaves them out.
EON_EW_TRIGGER = 10.0
EON_BAND_SLACK = 10.0
# eOn 3.7.0 is the first client whose RgpotPot treats backend uma with
# task_name omol as an isolated molecule. An older client keeps the cell
# periodic, wraps negative coordinates into it, and UmaPot refuses the call.
EON_MIN_VERSION = (3, 7, 0)
_VERSION = re.compile(r"\A\s*(\d+)\.(\d+)\.(\d+)")
# results.dat, sp.con and saddle.con are written when the job ends.
# These movies are appended during the search.
_MOVIES = {"neb": "neb_maximage.con", "dimer": "climb.con"}
_NORM_LINE = "convergence_metric = norm"
_ATOMIC_LINE = "convergence_metric = max_atom"


def with_atomic_metric(text: str) -> str:
    """Replace the adapter's single norm line. Any other count is an error."""
    if text.count(_NORM_LINE) != 1:
        raise RuntimeError("eOn config did not contain exactly one norm metric")
    return text.replace(_NORM_LINE, _ATOMIC_LINE)


def with_explicit_options(text: str, job: str) -> str:
    """Write the client keys ``config_text`` leaves at the eOn default.

    The numbers are the classical UMA campaign, not a looser stop.
    ``converged_force`` stays 0.0514 and the metric stays ``max_atom``.
    """
    text = with_atomic_metric(text)
    method = "opt_method = lbfgs\n"
    if text.count(method) != 1 or "max_move =" in text:
        raise RuntimeError("eOn optimizer block is not the adapter block")
    text = text.replace(method, method + f"max_move = {EON_MAX_MOVE_A}\n", 1)
    if job == "neb":
        marker = f"images = {EON_IMAGES}\n"
        if text.count(marker) != 1 or "spring =" in text:
            raise RuntimeError("eOn band block is not the adapter block")
        spring = (
            f"spring = {EON_SPRING_EV_A2}\n"
            "energy_weighted = true\n"
            f"ew_ksp_min = {EON_SPRING_MIN}\n"
            f"ew_ksp_max = {EON_SPRING_MAX}\n"
            f"ew_trigger = {EON_EW_TRIGGER}\n"
            "climbing_image_converged_only = true\n"
            f"climbing_image_band_slack = {EON_BAND_SLACK}\n"
        )
        text = text.replace(marker, marker + spring, 1)
    if "convergence_metric = norm" in text:
        raise RuntimeError("eOn norm metric was left in place")
    seed = re.findall(r"^random_seed = -?\d+\n", text, flags=re.MULTILINE)
    if len(seed) != 1 or "parallel =" in text or "[Debug]" in text:
        raise RuntimeError("eOn main block is not the adapter block")
    main = (
        "remove_net_force = true\n"
        "parallel = false\n"
        "single_threaded_client = true\n"
        "write_con_forces = false\n"
    )
    text = text.replace(seed[0], seed[0] + main, 1)
    return text.rstrip("\n") + "\n\n[Debug]\nwrite_movies = true\nwrite_movies_interval = 1\n"


def eon_client() -> Path | None:
    chosen = os.environ.get("EON_CLIENT", "")
    if chosen:
        path = Path(chosen)
        if path.is_file() and os.access(path, os.X_OK):
            return path
        return None
    from shutil import which

    found = which("eonclient")
    return Path(found) if found else None


def eon_engine() -> Path | None:
    chosen = os.environ.get("EON_ENGINE", "")
    if chosen:
        path = Path(chosen)
        return path if path.is_file() else None
    client = eon_client()
    if client is not None:
        installed = client.resolve().parent.parent / "lib" / "libuma_engine.so"
        if installed.is_file():
            return installed
    build = os.environ.get("GPR_NATIVE_BUILD", "")
    if not build:
        return None
    path = Path(build) / "subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so"
    return path if path.is_file() else None


def eon_version(client: Path) -> tuple[int, int, int]:
    """The release ``eonclient --version`` prints first."""
    proc = subprocess.run(
        [str(client), "--version"],
        capture_output=True,
        text=True,
        env=thread_env(),
        timeout=60,
        check=False,
    )
    match = _VERSION.match(proc.stdout)
    if proc.returncode != 0 or match is None:
        raise RuntimeError(f"{client} --version printed no release (return code {proc.returncode})")
    major, minor, patch = (int(part) for part in match.groups())
    return major, minor, patch


def require_isolated_client(client: Path) -> None:
    version = eon_version(client)
    if version < EON_MIN_VERSION:
        found = ".".join(str(part) for part in version)
        raise RuntimeError(
            f"eonclient {found} leaves UMA periodic; the eOn arm needs eOn 3.7.0 or newer"
        )


def eon_env() -> dict[str, str]:
    """One thread, and the torch library directory for the UMA packages.

    The AOTI library in each package needs libtorch.so and carries the run
    path of the machine that compiled it. libuma_engine.so does not load
    libtorch.so, so it comes from the torch this interpreter imports, the
    torch the build rule links the engine against.
    """
    import torch

    env = thread_env()
    folders = [str(Path(torch.__file__).resolve().parent / "lib")]
    if env.get("LD_LIBRARY_PATH"):
        folders.append(env["LD_LIBRARY_PATH"])
    env["LD_LIBRARY_PATH"] = ":".join(folders)
    return env


@contextmanager
def one_cpu():
    """Pin this thread to one free CPU of its mask while the client runs.

    The client inherits that mask, and eOn sizes its image pool from it.
    A lock per CPU keeps concurrent cells on different CPUs. A cell waits
    while every CPU of the mask runs another cell. The yielded descriptor
    holds the lock. A client that inherits it keeps its CPU when this
    process is killed.
    """
    mask = os.sched_getaffinity(0)
    folder = Path(tempfile.gettempdir()) / f"optbench-eon-cpus-{os.getuid()}"
    folder.mkdir(exist_ok=True)
    while True:
        for cpu in sorted(mask):
            handle = os.open(folder / f"{cpu}.lock", os.O_CREAT | os.O_RDWR, 0o600)
            try:
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                os.close(handle)
                continue
            try:
                os.sched_setaffinity(0, {cpu})
                yield handle
            finally:
                os.sched_setaffinity(0, mask)
                os.close(handle)
            return
        time.sleep(1.0)


def _clear_outputs(work: Path, job: str) -> None:
    """A rerun in the same seed directory must not score the earlier run."""
    for name in ("results.dat", "sp.con", "saddle.con", _MOVIES[job]):
        (work / name).unlink(missing_ok=True)


def _section_end(lines: list[str], start: int, counts: list[int], title: str) -> int | None:
    """The line after one block per component, or None when the kill cut it."""
    end = start
    for count in counts:
        if end + 1 >= len(lines) or title not in lines[end + 1]:
            return None
        end += 2 + count
    if end > len(lines) or not lines[end - 1].endswith("\n"):
        return None
    return end


def _optional_section(lines: list[str], start: int) -> int | None:
    """Where a section after the coordinates, such as forces, starts."""
    while start < len(lines) and not lines[start].strip():
        start += 1
    if start + 1 >= len(lines):
        return None
    title = lines[start + 1]
    if " of Component " not in title or title.lstrip().startswith("Coordinates "):
        return None
    return start


def last_whole_frame(path: Path):
    """The last frame of a CON file whose coordinates are whole.

    A frame the kill cut inside its coordinates is dropped. A frame whose
    coordinates are whole is kept when a later optional section is cut.
    """
    from ase.io import read

    lines = path.read_text().splitlines(keepends=True)
    start = 0
    last = None
    while start is not None:
        try:
            types = int(lines[start + 6].split()[0])
            counts = [int(word) for word in lines[start + 7].split()[:types]]
        except (IndexError, ValueError):
            break
        if types < 1 or len(counts) != types:
            break
        end = _section_end(lines, start + 9, counts, "Coordinates of Component")
        if end is None:
            break
        last = (start, end)
        section = _optional_section(lines, end)
        while section is not None and end is not None:
            end = _section_end(lines, section, counts, " of Component ")
            section = None if end is None else _optional_section(lines, end)
        start = end
    if last is None:
        raise RuntimeError(f"{path.name} has no complete frame")
    frame = io.StringIO("".join(lines[last[0] : last[1]]))
    return read(frame, index=-1, format="eon", parallel=False)


def eon_ini(job: str, model, charge: int, spin: int, engine, seed: int) -> str:
    """INI for one protocol cell. Every adapter knob is passed explicitly."""
    from optbench.engines.molecular.eon_config import config_text

    text = config_text(
        job,
        model,
        int(charge),
        int(spin),
        engine,
        FMAX_EV_A,
        EON_IMAGES,
        EON_MAX_ITERATIONS,
        int(seed),
        band="cineb",
        dimer_improved=True,
    )
    return with_explicit_options(text, job)


def _note(job: str) -> str:
    if job == "neb":
        band = (
            f"Climbing-image NEB uses {EON_IMAGES} images, sidpp, "
            f"spring {EON_SPRING_EV_A2} eV/A^2, energy_weighted true, "
            f"ew_ksp_min {EON_SPRING_MIN}, ew_ksp_max {EON_SPRING_MAX}, "
            f"ew_trigger {EON_EW_TRIGGER}, "
            "climbing_image_method true, ci_mmf false, "
            "climbing_image_converged_only true and "
            f"climbing_image_band_slack {EON_BAND_SLACK}. "
            "The product is rigidly superposed on the reactant. "
        )
    else:
        band = (
            "The dimer starts at the Cartesian midpoint. "
            f"displace_magnitude is {START_DISPLACEMENT_A} A. "
            "direction.dat is the product minus the reactant, "
            "in the atom order of pos.con. "
            "improved is true and opt_method is cg."
        )
    return (
        "eOn config_text wrote convergence_metric = norm. "
        "This arm replaces that one line with max_atom, the maximum "
        f"force on one atom, and sets converged_force to {FMAX_EV_A:.4f}. "
        f"max_iterations is {EON_MAX_ITERATIONS} so the {WALL_S} s wall binds. "
        "random_seed is the cell seed. No second displacement is added. "
        "The box is the UMA package molecular_box with pbc false. "
        f"max_move is {EON_MAX_MOVE_A} A. "
        "remove_net_force is true, parallel is false, single_threaded_client "
        "is true and the client runs on one CPU. "
        "write_movies is true with interval 1. When the wall "
        f"leaves no counter or no {'sp.con' if job == 'neb' else 'saddle.con'}, "
        f"the cell is scored on the last frame of {_MOVIES[job]} with whole "
        "coordinates, and force_calls stays empty without a counter. " + band
    )


def _eon_order(atoms) -> list[int]:
    """Original atom indices in the order ASE writes an eOn ``.con`` file."""
    order: list[int] = []
    for indices in atoms.symbols.indices().values():
        order.extend(int(index) for index in indices)
    return order


def package_box(base) -> float:
    """The molecular box the UMA package was traced at."""
    box = getattr(base, "box", None)
    if box is None:
        raise RuntimeError("the eOn arm needs calculator.box, the UMA molecular_box")
    value = float(box)
    if not value > 0.0:
        raise RuntimeError(f"UMA molecular_box {value} is not positive")
    return value


def aligned_product(reactant, product):
    """Product rigidly superposed on the reactant, atom for atom.

    eOn's NEB stop uses the climbing-image force after ``zeroTranslation``.
    A rigid offset between the endpoints puts a translation into the band
    tangent, and that removal then hides part of the raw force.
    """
    start = np.asarray(reactant.get_positions(), dtype=float)
    end = np.asarray(product.get_positions(), dtype=float)
    start_center = start.mean(axis=0)
    end_center = end.mean(axis=0)
    left = start - start_center
    right = end - end_center
    u, _singular, vt = np.linalg.svd(right.T @ left)
    sign = 1.0 if np.linalg.det(vt.T @ u.T) >= 0.0 else -1.0
    rotation = vt.T @ np.diag([1.0, 1.0, sign]) @ u.T
    aligned = product.copy()
    aligned.set_positions(right @ rotation.T + start_center, apply_constraint=False)
    return aligned


def _write_con(path: Path, atoms, box: float) -> None:
    from ase.io import write

    frame = atoms.copy()
    frame.set_cell([float(box)] * 3, scale_atoms=False, apply_constraint=False)
    frame.set_pbc(False)
    write(path, frame, format="eon", parallel=False, append=False)


def _write_geometries(job, reactant, product, work: Path, box: float) -> None:
    """The band endpoints, or the dimer start and its mode, for the client.

    ASE's eOn writer groups the atoms by species and numbers them again, and
    eOn keeps that order. direction.dat has no atom ids, and eOn gives row
    ``i`` to its atom ``i``. The dimer endpoints are grouped before either
    file is written, so the mode and the geometry have one order.
    """
    if job == "neb":
        _write_con(work / "reactant.con", reactant, box)
        _write_con(work / "product.con", aligned_product(reactant, product), box)
        return
    guess = midpoint(reactant, product)
    _write_con(work / "pos.con", guess, box)
    from optbench.engines.molecular.eon_config import direction_text

    if reactant.get_chemical_symbols() != product.get_chemical_symbols():
        raise ValueError("eOn dimer endpoints have different chemical symbols")
    order = _eon_order(guess)
    (work / "direction.dat").write_text(
        direction_text(
            reactant.get_positions()[order],
            product.get_positions()[order],
        )
    )


def _run(job: str, reactant, product, base, charge, spin, seed, work: Path, panel: str):
    note = _note(job)
    library = "eon"
    # A missing client never starts the clock. A client that returns does.
    wall = None
    timed_out = False
    search_calls = None
    try:
        client = eon_client()
        engine = eon_engine()
        package = getattr(base, "package", None)
        if client is None:
            raise FileNotFoundError(
                "eonclient is not on PATH and EON_CLIENT is unset or not executable"
            )
        if engine is None:
            raise FileNotFoundError(
                "libuma_engine.so was not found via EON_ENGINE or GPR_NATIVE_BUILD"
            )
        if package is None:
            raise FileNotFoundError("the eOn arm needs calculator.package, the UMA .pt2 path")
        require_isolated_client(client)
        work.mkdir(parents=True, exist_ok=True)
        # The client does not remove an earlier saddle. Scoring that file
        # would accept the previous attempt as this seed.
        _clear_outputs(work, job)
        (work / "config.ini").write_text(eon_ini(job, package, charge, spin, engine, seed))
        _write_geometries(job, reactant, product, work, package_box(base))
        with one_cpu() as lock:
            started = time.monotonic()
            rc, stdout, stderr, timed_out = run_bounded(
                [str(client)], work, eon_env(), WALL_S, pass_fds=(lock,)
            )
            wall = time.monotonic() - started
        (work / "eonclient.out").write_text(stdout)
        (work / "eonclient.err").write_text(stderr)
        from optbench.engines.molecular.eon_config import phase_calls, read_results

        counts = phase_calls(read_results(work / "results.dat"))
        search_calls = counts["search_calls"]
        if search_calls is None and not timed_out:
            raise RuntimeError("eOn results.dat has no force_calls_neb or force_calls_saddle")
        saddle_name = "sp.con" if job == "neb" else "saddle.con"
        saddle_path = work / saddle_name
        movie = work / _MOVIES[job]
        if timed_out and movie.is_file() and (search_calls is None or not saddle_path.is_file()):
            saddle = last_whole_frame(movie)
        elif saddle_path.is_file():
            from ase.io import read

            saddle = read(saddle_path, index=-1, format="eon", parallel=False)
        elif timed_out:
            raise RuntimeError(f"eOn wrote no {saddle_name} or {movie.name} before the wall")
        else:
            raise RuntimeError(f"eOn wrote no {saddle_name} (return code {rc})")
        counter = CountingCalculator(base)
        saddle.calc = counter.calc
        reason = "eOn wall" if timed_out else f"eOn return code {rc}"
        # _finish casts the count to int, so an unknown count is restored after it.
        row = _finish(
            panel,
            saddle,
            counter,
            0 if search_calls is None else search_calls,
            wall,
            False,
            reason,
            geometry_note=note,
            library=library,
            threshold_note=(
                f"Protocol force is {FMAX_EV_A:.4f} eV/A on one atom. "
                "optimizer_stopped is that check, not the eOn return code."
            ),
        )
        row["force_calls"] = search_calls
        return row
    except Exception as exc:
        if wall is None and isinstance(exc, TimeoutError):
            wall = WALL_S
        row = _failed(exc, wall, search_calls, geometry_note=note, library=library)
        if timed_out:
            row["stop_reason"] = "eOn wall"
        return row


def run_eon_neb(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    return _run("neb", reactant, product, base, charge, spin, seed, work, panel)


def run_eon_dimer(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    return _run("dimer", reactant, product, base, charge, spin, seed, work, panel)
