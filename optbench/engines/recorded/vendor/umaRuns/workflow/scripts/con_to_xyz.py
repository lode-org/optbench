#!/usr/bin/env -S uv run --script
# SPDX-License-Identifier: MIT
# /// script
# requires-python = ">=3.12"
# dependencies = ["readcon-chemfiles"]
# ///
"""Baker .con (Angstrom) to xyz for standalone DL-FIND."""
from __future__ import annotations

import sys
from pathlib import Path

import readcon as rc


def main() -> int:
    src = Path(sys.argv[1])
    dst = Path(sys.argv[2])
    atoms = rc.read_first_frame(str(src)).atoms
    out = [str(len(atoms)), src.name] + [f"{a.symbol} {a.x!r} {a.y!r} {a.z!r}" for a in atoms]
    dst.write_text("\n".join(out) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
