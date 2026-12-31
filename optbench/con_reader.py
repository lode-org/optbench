"""Read one eOn ``.con`` geometry through readcon.

Readers disagree on atom order, on held atoms and on what to do with a
cell that is skewed or empty. Each caller states its choice here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np


@dataclass(frozen=True)
class ConGeometry:
    """Writable arrays of one frame. ``cell`` holds the box lengths."""

    positions: np.ndarray
    fixed: np.ndarray
    symbols: list[str]
    cell: np.ndarray | None


def _choose(name: str, value: str, allowed: tuple[str, ...]) -> None:
    if value not in allowed:
        raise ValueError(f"{name} must be one of {', '.join(allowed)}, found {value!r}")


def _full_label(text: str) -> str:
    """Complete a bare ``Coordinates`` on line 11, the first label of a file.

    Archived Pt island files leave out the words "of Component 1" there.
    """
    lines = text.split("\n", 11)
    if len(lines) < 12 or lines[10] not in ("Coordinates", "Coordinates\r"):
        return text
    lines[10] = lines[10].replace("Coordinates", "Coordinates of Component 1")
    return "\n".join(lines)


def _box(
    lengths: np.ndarray,
    angles: np.ndarray,
    skewed: str,
    empty: str,
    tolerance: float,
) -> np.ndarray | None:
    if skewed != "keep" and not np.all(np.abs(angles - 90.0) < tolerance):
        if skewed == "refuse":
            raise ValueError("con cell is not orthorhombic")
        lengths = np.zeros(3, dtype=np.float64)
    if empty == "none" and not np.all(lengths > 0.0):
        return None
    return lengths


def read_geometry(
    text: str,
    *,
    order: Literal["file", "id"] = "file",
    fixed: Literal["mark", "refuse"] = "mark",
    skewed: Literal["refuse", "zero", "keep"] = "refuse",
    empty: Literal["keep", "none"] = "keep",
    angle_tolerance: float = 1e-6,
) -> ConGeometry:
    """First frame of ``.con`` text, every component included.

    ``order="id"`` sorts by the atom id column, which must be 0 to N-1.
    An atom with any held axis is fixed. ``fixed="refuse"`` rejects one.
    ``skewed`` covers a cell with an angle ``angle_tolerance`` or more
    from 90 degrees: refuse it, return zero lengths, or keep the lengths.
    ``empty="none"`` returns no cell when a length is not positive.
    A bare ``Coordinates`` as the first label is read as component 1.
    Text that is not a ``.con`` frame, or has no atoms, raises ``ValueError``.
    """
    # Processes that import a potential and read no geometry may lack readcon.
    import readcon

    _choose("order", order, ("file", "id"))
    _choose("fixed", fixed, ("mark", "refuse"))
    _choose("skewed", skewed, ("refuse", "zero", "keep"))
    _choose("empty", empty, ("keep", "none"))
    frames = readcon.read_con_string(_full_label(text))
    if len(frames) == 0 or len(frames[0].symbols) == 0:
        raise ValueError("con file has no atoms")
    frame = frames[0]
    held = np.any(frame.fixed_mask_array() != 0, axis=1)
    if fixed == "refuse" and held.any():
        raise ValueError("frozen atoms are not a minimization coordinate in this runner")
    cell = _box(
        np.array(frame.cell, dtype=np.float64),
        np.array(frame.angles, dtype=np.float64),
        skewed,
        empty,
        angle_tolerance,
    )
    positions = np.array(frame.xyz, dtype=np.float64)
    symbols = list(frame.symbols)
    if order == "id":
        ids = frame.atom_ids_array()
        ranked = np.argsort(ids, kind="stable")
        if not np.array_equal(ids[ranked], np.arange(len(ids))):
            raise ValueError("con atom ids are not a dense range from 0")
        positions = positions[ranked]
        held = held[ranked]
        symbols = [symbols[index] for index in ranked]
    return ConGeometry(positions, held, symbols, cell)
