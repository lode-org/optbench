"""Select the Python cell when the 600 s search cap fires.

The log frame and the timeout wrapper share the command text of the
runner. Signaling that frame signals the scheduler. The cell is the
Python process.
"""
from __future__ import annotations

from pathlib import Path


def is_cell_runner(argv0: str) -> bool:
    """True when this process is the Python cell, not the frame around it."""
    name = Path(argv0).name
    return name == "python" or name.startswith("python3")
