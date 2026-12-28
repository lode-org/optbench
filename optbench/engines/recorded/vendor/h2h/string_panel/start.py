"""Shared start for every method in one string-family run.

The orientation is a unit vector drawn from a normal distribution with the
run seed. The start is the panel reactant moved 0.02 A along that vector,
the canonical gpridge distance step, and then translated so the reactant
center of mass sits at the middle of the panel box. The product receives
the same translation and is not otherwise moved. A path is the ASE IDPP
chain between those two endpoints.
"""
from __future__ import annotations

import inspect
from pathlib import Path

import numpy as np

DIST_SP_A = 0.02


def emit(name, value) -> None:
    frame = inspect.currentframe().f_back
    filename = Path(frame.f_code.co_filename).name
    print(f"{filename}:{frame.f_lineno}: {name}={value}", flush=True)


def unit_orientation(n_atoms: int, seed: int) -> np.ndarray:
    rng = np.random.Generator(np.random.MT19937(int(seed)))
    draw = rng.normal(0.0, 1.0, size=(n_atoms, 3))
    norm = float(np.linalg.norm(draw))
    if norm <= 1e-15:
        raise RuntimeError("seeded orientation vanished")
    return draw / norm


def place_in_cell(positions, box: float, margin: float = 0.5):
    """Shift a geometry so every atom lies inside the traced model cell.

    The compiled neighbor list indexes bins of that cell. Centering the
    center of mass can leave an asymmetric molecule outside the cell even
    when the molecule itself fits. The bounding box is placed with a margin
    when it fits. A molecule larger than the cell is left unchanged and
    reported, because folding it would change distances.
    """
    pos = np.asarray(positions, dtype=float).copy()
    span = pos.max(axis=0) - pos.min(axis=0)
    room = float(box) - 2.0 * margin
    if float(span.max()) > room:
        return pos, False
    pos = pos - pos.min(axis=0) + (float(box) - span) / 2.0
    return pos, True


def evaluate_placed(backend, atoms, box: float):
    """Evaluate atoms, then retry with the cell gprn actually passes.

    The published CON files declare a zero cell. gprn forwards that cell
    under --gp-nonperiodic. A finite vacuum box walks some AOTI neighbor
    lists off the end of their bins, so a status error is retried with a
    zero cell and the same coordinates. A geometry that still fails and
    fits in the panel box is placed inside that box for one last try.
    """
    from ase.calculators.calculator import all_changes
    try:
        backend.calculate(atoms, ["energy", "forces"], all_changes)
        return
    except RuntimeError as first:
        if "status" not in str(first):
            raise
    atoms.set_cell([0.0, 0.0, 0.0])
    try:
        backend.calculate(atoms, ["energy", "forces"], all_changes)
        return
    except RuntimeError:
        pass
    placed, fits = place_in_cell(atoms.positions, box)
    if not fits:
        raise first
    atoms.set_cell([float(box)] * 3)
    atoms.positions = placed
    backend.calculate(atoms, ["energy", "forces"], all_changes)


def displace_start(reactant, product, seed: int, box: float):
    """Return reactant, product, orientation. Both geometries share one translation."""
    reactant = reactant.copy()
    product = product.copy()
    orientation = unit_orientation(len(reactant), seed)
    reactant.positions = reactant.positions + DIST_SP_A * orientation
    shift = np.full(3, float(box) / 2.0) - reactant.positions.mean(axis=0)
    reactant.positions = reactant.positions + shift
    product.positions = product.positions + shift
    return reactant, product, orientation


def idpp_coordinates(reactant, product, n_images: int) -> np.ndarray:
    """IDPP images, including the two endpoints, as rows of length 3N.

    The optimized chain has at most 18 images, the same count gpridge uses.
    A finer count is a sample of that chain, not a Cartesian midpoint and not
    a fresh optimization of hundreds of images.
    """
    from ase.mep import NEB

    if n_images < 3:
        raise ValueError("an IDPP path needs the endpoints and one interior image")
    coarse_count = min(int(n_images), 18)
    images = [reactant.copy()]
    for _ in range(coarse_count - 2):
        images.append(reactant.copy())
    images.append(product.copy())
    band = NEB(images, k=0.1, climb=False, method="improvedtangent", parallel=False, remove_rotation_and_translation=False, world=None, allow_shared_calculator=False, precon=None)
    band.interpolate(method="idpp", mic=False, apply_constraint=None)
    coarse = np.stack([image.positions.reshape(-1) for image in images])
    if coarse_count == n_images:
        return coarse
    length = np.zeros(coarse_count)
    length[1:] = np.cumsum(np.linalg.norm(np.diff(coarse, axis=0), axis=1))
    if length[-1] <= 1e-15:
        return np.repeat(coarse[:1], n_images, axis=0)
    targets = np.linspace(0.0, float(length[-1]), int(n_images))
    return np.vstack([np.interp(targets, length, coarse[:, column]) for column in range(coarse.shape[1])]).T


def cartesian_midpoint_rms(reactant, product, path: np.ndarray) -> float:
    middle = path[len(path) // 2].reshape(-1, 3)
    cartesian = 0.5 * (np.asarray(reactant.positions) + np.asarray(product.positions))
    return float(np.sqrt(np.mean((middle - cartesian) ** 2)))


def write_con(template: str, positions, dest: Path) -> None:
    import readcon

    frame = readcon.read_first_frame(template)
    for atom, xyz in zip(frame.atoms, positions):
        atom.x = float(xyz[0])
        atom.y = float(xyz[1])
        atom.z = float(xyz[2])
    readcon.write_con(str(dest), [frame])


def write_orientation(path: Path, orientation: np.ndarray) -> None:
    lines = [f"{row[0]:.16e} {row[1]:.16e} {row[2]:.16e}" for row in orientation]
    path.write_text("\n".join(lines) + "\n")


def harness_fault(text: str) -> bool:
    folded = text.lower()
    markers = (
        "cpp_fused_index_select",
        "index out of bounds",
        "aotinductor",
        "aoti_torch",
        "umacontract",
    )
    return any(marker in folded for marker in markers)
