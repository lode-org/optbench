"""CatLearn 0.6.2 ML-NEB on the molecular OptBench protocol.

The pinned constructor is ``catlearn.optimize.mlneb.MLNEB``. It has no seed
argument. ``n_images`` defaults to 0.25, which is a spacing in Angstrom, and
``k`` defaults to a spring the library derives. This arm passes an integer
image count of 11 and a spring of 5.0 eV/A^2.

ASE 3.26 does not export ``ase.parallel.rank``, and ``Optimizer.converged``
requires the gradient. Both are set here before ML-NEB is constructed. The
force loop of the surrogate stores arrays of one element in single elements,
which NumPy 2.4 and later refuse, so it is given scalars.
"""

from __future__ import annotations

import contextlib
import io
import json
import math
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np

from optbench.engines.molecular.arms import _failed, _finish
from optbench.engines.molecular.protocol import (
    FMAX_EV_A,
    WALL_S,
    CountingCalculator,
    WallBudget,
    seeded_displacement,
)
from optbench.engines.molecular.subprocess_budget import run_bounded, thread_env

CHILD_ENV = "OPTBENCH_CATLEARN_CHILD"
SEARCH_LEDGER = "search_calls.txt"
# The ulm magic, tag, version, item count, table position and first offset.
ULM_HEADER_BYTES = 56
# A full offset table moves behind the last item. The item count, then its new bytes.
ULM_MOVED_TABLES = {1 + 42**move: 8 * 42 ** (move + 1) for move in range(4)}

CATLEARN_IMAGES = 11
CATLEARN_SPRING_EV_A2 = 5.0
CATLEARN_STEPS = 100000
CATLEARN_ML_STEPS = 750
CATLEARN_UNCERTAINTY_EV = 0.05
CATLEARN_MAX_STEP = 0.25
CATLEARN_DT = 0.025
CATLEARN_ACQUISITION = "acq_5"


def catlearn_spring(reactant, product, n_images: int = CATLEARN_IMAGES) -> float:
    """Explicit spring in eV/A^2, the same value the GPRidge band uses."""
    del reactant, product, n_images
    return float(CATLEARN_SPRING_EV_A2)


def cartesian_band(reactant, product, seed: int, n_images: int = CATLEARN_IMAGES):
    """Cartesian images. Internal frames take ``seeded_displacement``."""
    frames = []
    displacement = seeded_displacement(reactant.positions.shape, int(seed))
    for image in range(n_images):
        weight = image / (n_images - 1)
        frame = reactant.copy()
        frame.set_positions(
            (1.0 - weight) * reactant.get_positions() + weight * product.get_positions(),
            apply_constraint=False,
        )
        if 0 < image < n_images - 1:
            frame.set_positions(frame.get_positions() + displacement, apply_constraint=False)
        frames.append(frame)
    return frames, catlearn_spring(reactant, product, n_images)


def constructor_kwargs(frames, spring: float, calculator) -> dict:
    """Every ``MLNEB`` argument after the two endpoints.

    ``n_images`` is the integer count, not the 0.25 Angstrom spacing.
    ``k`` is the spring in eV/A^2. ``prev_calculations`` is None, so the
    training set starts as the two endpoints and nothing else.
    """
    return {
        "prev_calculations": None,
        "n_images": len(frames),
        "k": float(spring),
        "interpolation": frames,
        "mic": False,
        "neb_method": "improvedtangent",
        "ase_calc": calculator,
        "restart": False,
        "force_consistent": False,
    }


def mlneb_arguments(trajectory: Path) -> dict:
    """Every ``MLNEB.run`` knob. ``fmax`` is the protocol force, not 0.05."""
    return {
        "fmax": FMAX_EV_A,
        "unc_convergence": CATLEARN_UNCERTAINTY_EV,
        "steps": CATLEARN_STEPS,
        "trajectory": str(trajectory),
        "acquisition": CATLEARN_ACQUISITION,
        "dt": CATLEARN_DT,
        "ml_steps": CATLEARN_ML_STEPS,
        "max_step": CATLEARN_MAX_STEP,
        "sequential": False,
        "full_output": False,
    }


def _note(n_images: int, spring: float) -> str:
    return (
        f"CatLearn ML-NEB 0.6.2, {n_images} images, spring k={spring:.6g} eV/A^2, "
        "neb_method improvedtangent, "
        "mic false, restart false, force_consistent false, interpolation an "
        "explicit Cartesian list. Internal images are shifted by "
        "seeded_displacement because MLNEB has no seed argument. "
        f"np.random.seed is also set. run fmax is {FMAX_EV_A:.4f} eV/A, "
        f"unc_convergence {CATLEARN_UNCERTAINTY_EV} eV, steps {CATLEARN_STEPS}, "
        f"ml_steps {CATLEARN_ML_STEPS}, max_step {CATLEARN_MAX_STEP}, "
        f"dt {CATLEARN_DT}, acquisition {CATLEARN_ACQUISITION}. "
        "The scored geometry is the last interior structure ML-NEB "
        "evaluated. "
        "The two endpoints are excluded, including a later copy of either end. "
        "The atomic force is evaluated again on that geometry because the "
        "calculator keeps only the last training row. "
        "ase.parallel.rank and MDMin.converged() are shimmed for ASE 3.26, "
        "and the force loop of the surrogate stores scalars."
    )


_ORIGINAL_LOAD = None


def _load_mlneb():
    from ase import parallel

    if not hasattr(parallel, "rank"):
        parallel.rank = parallel.world.rank
    from optbench.engines.molecular.catlearn_compat import (
        alias_legacy_ase,
        patch_catlearn_mask,
        patch_catlearn_neb,
        patch_catlearn_scalars,
    )

    alias_legacy_ase()
    from ase.optimize.optimize import Optimizer
    from catlearn.optimize import mlneb

    if not getattr(mlneb.MDMin, "_molecular_gradient", False):
        base = mlneb.MDMin

        class MDMinCompat(base):
            _molecular_gradient = True

            def converged(self, gradient=None):
                if gradient is None:
                    gradient = self.optimizable.get_gradient()
                return Optimizer.converged(self, gradient)

        mlneb.MDMin = MDMinCompat
    patch_catlearn_mask()
    patch_catlearn_neb()
    patch_catlearn_scalars()
    return mlneb.MLNEB


_ORIGINAL_LOAD = _load_mlneb


def _freeze(frame, counter: CountingCalculator, charge: int, spin: int):
    from ase.calculators.singlepoint import SinglePointCalculator

    frame.info.update({"charge": int(charge), "spin": int(spin)})
    frame.calc = counter.calc
    energy = float(frame.get_potential_energy())
    forces = np.array(frame.get_forces(), dtype=float, copy=True)
    frame.calc = SinglePointCalculator(frame, energy=energy, forces=forces)
    return frame


def _training_rows(train, reactant) -> np.ndarray:
    """Flat Cartesian rows. ``list_train`` is ``(n, 3N)`` after ``eval_and_append``."""
    width = int(np.asarray(reactant.get_positions()).size)
    array = np.asarray(train, dtype=float)
    if array.ndim == 1:
        array = array.reshape(1, -1)
    rows = array.reshape(array.shape[0], -1)
    if rows.shape[1] < width:
        raise RuntimeError("CatLearn training rows are shorter than the geometry")
    return rows[:, :width]


def _highest(neb, reactant, counter: CountingCalculator):
    """The last interior geometry CatLearn evaluated.

    ``MLNEB.run`` tests ``list_gradients[-1]`` against ``fmax``. That last
    ``eval_and_append`` point is the climbing image of a converged path.
    The highest-energy training row is an earlier sample on the way up the
    barrier, so it is not the scored geometry. A later row that repeats
    either endpoint is not a candidate.

    ``eval_and_append`` leaves ``calculator.results`` on the last row. Those
    forces are dropped. The next force call evaluates the chosen point.
    """
    rows = _training_rows(neb.list_train, reactant)
    targets = np.asarray(neb.list_targets, dtype=float).reshape(-1)
    if len(targets) != len(rows) or len(targets) == 0:
        raise RuntimeError("CatLearn training energies do not match geometries")
    endpoints = rows[:2]
    candidates = []
    for index, row in enumerate(rows):
        if any(np.allclose(row, end, rtol=0.0, atol=1e-8) for end in endpoints):
            continue
        candidates.append(index)
    if not candidates:
        raise RuntimeError("CatLearn evaluated no internal geometry")
    best = candidates[-1]
    probe = reactant.copy()
    probe.set_positions(rows[best].reshape(-1, 3), apply_constraint=False)
    probe.calc = counter.calc
    cached = getattr(counter.calc, "results", None)
    if isinstance(cached, dict):
        counter.calc.results = {}
    return probe


def _save_search_calls(ledger: Path, calls: int) -> None:
    # A SIGKILL can land mid-write, so the count is swapped in whole.
    partial = ledger.with_name(ledger.name + ".partial")
    partial.write_text(f"{calls}\n")
    os.replace(partial, ledger)


def _saved_search_calls(ledger: Path) -> int | None:
    """The completed search calls the child saved, or None when it saved none."""
    text = ledger.read_text().strip() if ledger.is_file() else ""
    return int(text) if text.isdigit() else None


@contextlib.contextmanager
def _search_ledger(counter: CountingCalculator, ledger: Path):
    """Save the completed oracle calls of this block after every one of them.

    The rescore and the index-one Hessian run after the block, so a kill
    during either leaves the search count alone.
    """
    calculate = counter.calc.calculate
    before = counter.n_returned

    def counted(*args, **kwargs):
        calculate(*args, **kwargs)
        _save_search_calls(ledger, counter.n_returned - before)

    _save_search_calls(ledger, 0)
    counter.calc.calculate = counted
    try:
        yield
    finally:
        del counter.calc.calculate


def _run_catlearn_here(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    frames, spring = cartesian_band(reactant, product, seed)
    note = _note(len(frames), spring)
    counter = CountingCalculator(base)
    clock = None
    # The search calls that returned, plus the rescore once it returns.
    # The Hessian runs after the last update, so an error there adds nothing.
    calls = 0
    previous = Path.cwd()
    try:
        work.mkdir(parents=True, exist_ok=True)
        os.chdir(work)
        for frame in (frames[0], frames[-1]):
            _freeze(frame, counter, charge, spin)
        for frame in frames[1:-1]:
            frame.info.update({"charge": int(charge), "spin": int(spin)})
        mlneb = _load_mlneb()
        log_path = work / "mlneb.log"
        with (
            log_path.open("w") as log,
            contextlib.redirect_stdout(log),
            contextlib.redirect_stderr(log),
        ):
            np.random.seed(int(seed))
            neb = mlneb(
                frames[0],
                frames[-1],
                **constructor_kwargs(frames, spring, counter.calc),
            )
            prepared = counter.n_returned
            stop_reason = "CatLearn MLNEB.run returned"
            try:
                with WallBudget(WALL_S) as clock, _search_ledger(counter, work / SEARCH_LEDGER):
                    neb.run(**mlneb_arguments(work / "ML_NEB_catlearn.traj"))
            except TimeoutError:
                stop_reason = "CatLearn wall"
            finally:
                calls = counter.n_returned - prepared
        chosen = _highest(neb, reactant, counter)
        chosen.info.update({"charge": int(charge), "spin": int(spin)})
        chosen.get_forces()
        calls = counter.n_returned - prepared
        return _finish(
            panel,
            chosen,
            counter,
            calls,
            clock.elapsed,
            False,
            stop_reason,
            geometry_note=note,
            library="catlearn",
            threshold_note=(
                f"MLNEB.run fmax is {FMAX_EV_A:.4f} eV/A. "
                "The library also stops its surrogate MDMin at 0.85 times that value. "
                "The row's optimizer_stopped is the protocol atomic force."
            ),
        )
    except Exception as exc:
        elapsed = None if clock is None else clock.elapsed
        return _failed(exc, elapsed, calls, geometry_note=note, library="catlearn")
    finally:
        os.chdir(previous)


def _array_spans(item: dict):
    """The first byte of every array a ulm JSON names, and the byte after its last."""
    for name, value in item.items():
        if name.endswith("."):
            if "ndarray" in value:
                shape, dtype, first = value["ndarray"]
                yield first, first + math.prod(shape) * np.dtype(dtype).itemsize
            else:
                yield from _array_spans(value)


def _frame_start(text: bytes, end: int) -> int | None:
    """The first byte of the frame whose JSON is ``text``, or None for another object.

    The arrays of a frame end at ``end``, where the length of its JSON begins.
    """
    try:
        item = json.loads(text)
        firsts, stops = zip(*_array_spans(item), strict=True)
    except Exception:  # noqa: BLE001 - array bytes can hold any JSON and any dtype text
        return None
    return min(firsts) if "positions." in item and max(stops) == end else None


def _whole_frames(path: Path) -> list:
    """The leading whole frames of an ASE trajectory, even when its tail is torn.

    A ulm item is its arrays, then the length of its JSON, then the JSON, so
    an item with a whole JSON is whole. The offset table moves behind item 2
    and item 43, and a torn tail can take it from frames that are intact.
    The items are therefore found by their JSON, and the table is rebuilt.

    An object inside array bytes can look like an item. Every item begins
    where the one before it ended, so the longest such run ASE reads is the file.
    """
    from ase.io.trajectory import TrajectoryReader

    data = path.read_bytes()
    # The items of every run, and the byte where its next item begins.
    runs = [([], ULM_HEADER_BYTES)]
    start = data.find(b'{"')
    while start != -1:
        offset = start - 8
        stop = start + int.from_bytes(data[max(offset, 0) : start], "little")
        first = _frame_start(data[start:stop], offset) if stop <= len(data) else None
        if first is not None:
            # ulm pads an array and an offset table to eight bytes.
            longer = [[*run, offset] for run, after in runs if 0 <= first - after < 8]
            runs.extend((run, stop + ULM_MOVED_TABLES.get(len(run), 0)) for run in longer)
        start = data.find(b'{"', start + 1)
    # A frame's JSON is behind every object in its arrays, so the later run goes first on a tie.
    # A run ASE cannot read gives way to the next one. The items before the bad one are a run too.
    for offsets in sorted((run for run, _ in reversed(runs) if run), key=len, reverse=True):
        # Bytes 24 to 48 are the ulm version, the item count and the table position.
        header = data[:24] + np.array([3, len(offsets), len(data)], dtype="<i8").tobytes()
        table = np.array(offsets, dtype="<i8").tobytes()
        # ASE can raise any error on an object that is not a frame.
        with (
            contextlib.suppress(Exception),
            TrajectoryReader(io.BytesIO(header + data[48:] + table)) as reader,
        ):
            return [reader[index] for index in range(len(reader))]
    return []


def _last_evaluated(work: Path, reactant, product):
    """The last interior frame of ``evaluated_structures.traj`` and the search calls.

    MLNEB writes the two endpoints first, and they are not search calls.
    Each later frame is one oracle point.
    """
    path = work / "evaluated_structures.traj"
    if not path.is_file():
        raise RuntimeError("CatLearn wrote no evaluated_structures.traj")
    frames = _whole_frames(path)
    ends = (reactant.get_positions(), product.get_positions())
    if len(frames) < 2 or not all(
        np.allclose(frame.get_positions(), end, rtol=0.0, atol=1e-8)
        for frame, end in zip(frames[:2], ends)
    ):
        raise RuntimeError("evaluated_structures.traj does not start with the two endpoints")
    interior = [
        frame
        for frame in frames
        if not any(np.allclose(frame.get_positions(), end, rtol=0.0, atol=1e-8) for end in ends)
    ]
    if not interior:
        raise RuntimeError("CatLearn evaluated no internal geometry")
    probe = reactant.copy()
    probe.set_positions(interior[-1].get_positions(), apply_constraint=False)
    return probe, len(frames) - 2


def _calculator_spec(base, charge, spin):
    """A UMA package is reopened in the child. Other calculators are pickled."""
    package = getattr(base, "package", None)
    if package is not None:
        return ("uma", str(Path(package).resolve()), int(charge), int(spin))
    return ("pickle", base)


def _calculator_from_spec(spec):
    if spec[0] == "uma":
        from optbench.engines.molecular.potential import UmaPackageCalculator

        return UmaPackageCalculator(Path(spec[1]), spec[2], spec[3])
    return spec[1]


def _child_main(work: Path) -> int:
    global WALL_S
    from optbench.engines.molecular.protocol import pin_one_thread

    pin_one_thread()
    WALL_S = int(os.environ.get("OPTBENCH_CATLEARN_WALL_S", WALL_S))
    reactant, product, spec, charge, spin, seed, panel = pickle.loads(
        (work / "catlearn_input.pkl").read_bytes()
    )
    base = _calculator_from_spec(spec)
    row = _run_catlearn_here(reactant, product, base, charge, spin, seed, work, panel)
    (work / "catlearn_row.pkl").write_bytes(pickle.dumps(row))
    return 0


def run_catlearn(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    """Run ML-NEB in a child so the 600 s wall can kill a BLAS kernel."""
    work = Path(work)
    if os.environ.get(CHILD_ENV) == "1" or _load_mlneb is not _ORIGINAL_LOAD:
        return _run_catlearn_here(reactant, product, base, charge, spin, seed, work, panel)
    work = work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    spec = _calculator_spec(base, charge, spin)
    (work / "catlearn_input.pkl").write_bytes(
        pickle.dumps((reactant, product, spec, charge, spin, seed, panel))
    )
    ledger = work / SEARCH_LEDGER
    for stale in (work / "evaluated_structures.traj", ledger):
        stale.unlink(missing_ok=True)
    row_path = work / "catlearn_row.pkl"
    if row_path.exists():
        row_path.unlink()
    env = thread_env()
    env[CHILD_ENV] = "1"
    env["OPTBENCH_CATLEARN_WALL_S"] = str(int(WALL_S))
    # The child unpickles the calculator, so it needs every import path
    # the parent used, including a test module that is not the repo root.
    entries = []
    for entry in list(sys.path) + env.get("PYTHONPATH", "").split(os.pathsep):
        if entry and entry not in entries:
            entries.append(entry)
    root = str(Path(__file__).resolve().parents[3])
    if root not in entries:
        entries.insert(0, root)
    env["PYTHONPATH"] = os.pathsep.join(entries)
    started = time.monotonic()
    code, _stdout, stderr, timed_out = run_bounded(
        [sys.executable, "-m", "optbench.engines.molecular.catlearn_arm", str(work)],
        work,
        env,
        WALL_S,
    )
    wall = time.monotonic() - started
    if not timed_out and code == 0 and row_path.is_file():
        return pickle.loads(row_path.read_bytes())
    frames, spring = cartesian_band(reactant, product, seed)
    note = _note(len(frames), spring)
    calls = _saved_search_calls(ledger)
    if not timed_out:
        # A crashed child is not scored, so the parent makes no oracle call.
        # A trajectory without a whole interior frame leaves the saved count.
        with contextlib.suppress(OSError, RuntimeError, ValueError):
            _, evaluated = _last_evaluated(work, reactant, product)
            calls = max(evaluated, calls or 0)
        lines = stderr.strip().splitlines()
        detail = lines[-1] if lines else f"CatLearn child exit {code}"
        return _failed(RuntimeError(detail), wall, calls, geometry_note=note, library="catlearn")
    counter = CountingCalculator(base)
    try:
        chosen, evaluated = _last_evaluated(work, reactant, product)
        # The child saves its count before MLNEB writes the frame.
        calls = max(evaluated, calls or 0)
        chosen.info.update({"charge": int(charge), "spin": int(spin)})
        chosen.calc = counter.calc
        chosen.get_forces()
        # The normal row counts its rescore as a search call, so this row does too.
        calls += counter.n_returned
        return _finish(
            panel,
            chosen,
            counter,
            calls,
            float(WALL_S),
            False,
            "CatLearn wall",
            geometry_note=note,
            library="catlearn",
        )
    except Exception:  # noqa: BLE001 - any calculator error keeps the count
        return _failed(
            TimeoutError("search wall budget exhausted"),
            float(WALL_S),
            calls,
            geometry_note=note,
            library="catlearn",
        )


if __name__ == "__main__":
    raise SystemExit(_child_main(Path(sys.argv[1])))
