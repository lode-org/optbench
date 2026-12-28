#!/usr/bin/env python3
"""Copy the run tree and strip host paths from the shipped logs."""
from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

NEEDLES = ("/users/home", "/workspace", "/src", "/home", "/tmp", "/opt")


def clean(text: str) -> str:
    for needle in NEEDLES:
        text = text.replace(needle, "[filtered]")
    return text


def main() -> int:
    source = Path(sys.argv[1])
    dest = Path(sys.argv[2])
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    for path in source.rglob("*"):
        if not path.is_file():
            continue
        target = dest / path.relative_to(source)
        target.parent.mkdir(parents=True, exist_ok=True)
        if path.suffix == ".log":
            target.write_text(clean(path.read_text(errors="replace")))
        else:
            shutil.copyfile(path, target)
    print(f"filtered {source} -> {dest}")
    return 0


if __name__ == "__main__":
    os.environ.setdefault("TMPDIR", "/src/scratch")
    sys.exit(main())
