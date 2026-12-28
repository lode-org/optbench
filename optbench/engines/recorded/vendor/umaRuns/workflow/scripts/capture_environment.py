# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Record what the campaign actually ran on.

A deposit that carries results and not the environment cannot be
repeated: the reader gets numbers and no way to reach them. This writes
the interpreter inventories, the driver's own version and linkage, the
git provenance of every source tree involved, and the digests of the
compiled potential packages.

Determinism is recorded rather than claimed. The drivers take a seed
and it is passed, but the searches are not bit-reproducible across
thread counts: floating-point reduction order changes with the number
of threads and shifts outer-iteration counts. What is reproducible is
the configuration, the inputs and the software revision, which is what
lets a rerun be compared rather than assumed identical.
"""

import argparse
import hashlib
import json
import pathlib
import shutil
import subprocess
import sys


def run(cmd, cwd=None):
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd,
                           timeout=120)
        return p.stdout.strip() if p.returncode == 0 else None
    except (OSError, subprocess.SubprocessError):
        return None


def git_provenance(root: pathlib.Path) -> dict:
    if not root.exists():
        return {"path": str(root), "present": False}
    return {
        "path": str(root),
        "present": True,
        "head": run(["git", "rev-parse", "HEAD"], cwd=root),
        "describe": run(["git", "describe", "--tags", "--always"], cwd=root),
        "dirty": bool(run(["git", "status", "--porcelain"], cwd=root)),
    }


def digest(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=pathlib.Path, required=True)
    ap.add_argument("--source-root", type=pathlib.Path, action="append",
                    default=[], help="a git tree to record; repeatable")
    ap.add_argument("--python", action="append", default=[],
                    help="an interpreter whose packages to inventory")
    ap.add_argument("--driver", action="append", default=[],
                    help="a built binary to record")
    ap.add_argument("--packages", type=pathlib.Path,
                    help="directory of .pt2 potential packages")
    a = ap.parse_args()

    doc = {
        "sources": [git_provenance(pathlib.Path(r)) for r in a.source_root],
        "interpreters": [],
        "drivers": [],
        "packages": [],
        "determinism": {
            "seed_passed": True,
            "bit_reproducible": False,
            "why": ("reduction order varies with thread count and shifts "
                    "outer-iteration counts; configuration and inputs are "
                    "pinned, the trajectory is not bit-identical"),
        },
    }

    for py in a.python:
        if shutil.which(py) is None and not pathlib.Path(py).exists():
            doc["interpreters"].append({"path": py, "present": False})
            continue
        doc["interpreters"].append({
            "path": py,
            "present": True,
            "version": run([py, "--version"]),
            "freeze": (run([py, "-m", "pip", "freeze"]) or "").splitlines(),
        })

    for d in a.driver:
        p = pathlib.Path(d)
        if not p.exists():
            doc["drivers"].append({"path": d, "present": False})
            continue
        doc["drivers"].append({
            "path": d,
            "sha256": digest(p),
            "bytes": p.stat().st_size,
            "ldd": (run(["ldd", d]) or "").splitlines(),
        })

    if a.packages and a.packages.is_dir():
        for f in sorted(a.packages.glob("*.pt2")):
            doc["packages"].append({
                "name": f.name, "bytes": f.stat().st_size,
                "sha256": digest(f),
            })

    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(doc, indent=1) + "\n")
    print("%s: %d sources, %d interpreters, %d drivers, %d packages"
          % (a.out, len(doc["sources"]), len(doc["interpreters"]),
             len(doc["drivers"]), len(doc["packages"])))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
