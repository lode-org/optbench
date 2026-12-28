# /// script
# requires-python = ">=3.11"
# dependencies = ["readcon-chemfiles", "xyzrender>=0.1.3"]
# ///
"""Animate a run's path as a trajectory GIF.

A converged saddle is a number in a table; the path that reached it is
not, and a band that ends on the wrong channel looks exactly like one
that ends on the right channel until someone watches it move. The
animation is the cheapest way to see which happened.

The band is written as a multi-frame con, and xyzrender reads xyz, so
the frames are converted through readcon rather than through a second
implementation of the con format. Frame order is the band order, from
reactant to product, so the animation runs along the path rather than
in the order observations were bought.
"""

import argparse
import pathlib
import shutil
import subprocess
import sys

import readcon as rc


def con_to_xyz(con: pathlib.Path, xyz: pathlib.Path) -> int:
    frames = rc.read_all_frames(str(con))
    if not frames:
        raise ValueError(f"no frames in {con}")
    lines = []
    for n, frame in enumerate(frames):
        lines.append(str(len(frame.atoms)))
        lines.append(f"frame {n}")
        for a in frame.atoms:
            lines.append(f"{a.symbol} {a.x:.10f} {a.y:.10f} {a.z:.10f}")
    xyz.write_text("\n".join(lines) + "\n")
    return len(frames)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--con", type=pathlib.Path, required=True,
                    help="multi-frame con written by the run")
    ap.add_argument("--out", type=pathlib.Path, required=True,
                    help="output .gif")
    ap.add_argument("--fps", type=int, default=8)
    ap.add_argument("--canvas", default="600")
    ap.add_argument("--xyzrender", default="xyzrender")
    a = ap.parse_args()

    if shutil.which(a.xyzrender) is None:
        print(f"{a.xyzrender} not on PATH", file=sys.stderr)
        return 1

    a.out.parent.mkdir(parents=True, exist_ok=True)
    xyz = a.out.with_suffix(".xyz")
    n = con_to_xyz(a.con, xyz)

    cmd = [a.xyzrender, str(xyz), "--gif-trj", "--trj-bonds",
           "-go", str(a.out), "--gif-fps", str(a.fps),
           "-S", str(a.canvas)]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0 or not a.out.exists():
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()
        print("xyzrender failed: " + (tail[-1][:200] if tail else "no output"),
              file=sys.stderr)
        return 1
    print(f"{a.out} ({n} frames)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
