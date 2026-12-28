# /// script
# requires-python = ">=3.11"
# dependencies = ["readcon-chemfiles", "numpy"]
# ///
"""Turn a relaxed band into the starting point of a dimer search.

The Birkholz-Schlegel set is run single-ended here, and a single-ended
search needs a geometry near the saddle and a direction to follow. It
does not need a converged band: the band is only being asked where the
barrier top is and which way the path runs through it, which a loose
relaxation already answers.

The geometry is the band's highest-energy image, which ``gprn`` names on
its own output as the max-energy image index rather than leaving it to
be recomputed here from energies the band already knows.

The direction is the central difference across that image,
:math:`\\tau = (R_{k+1} - R_{k-1}) / \\lVert R_{k+1} - R_{k-1} \\rVert`.
The central difference is the discrete tangent to the path at the image,
so it points along the reaction coordinate rather than along whichever
mode happens to be softest, and normalising is required because the
dimer takes a unit orientation.

The peak cannot be an endpoint: an endpoint has no image on one side,
and a band whose maximum sits at an end has not found a barrier at all.
That case is reported rather than patched, because a fallback direction
would hand the dimer a confident-looking guess derived from nothing.
"""

import argparse
import pathlib
import re
import sys

import numpy as np
import readcon as rc

_PEAK = re.compile(r"Max-energy image index:\s*(\d+)")


def peak_index(log_text: str) -> int:
    hits = _PEAK.findall(log_text)
    if not hits:
        raise ValueError("no 'Max-energy image index' line in the band log")
    # A restarted band prints the line once per report; the last one
    # describes the band that was actually written.
    return int(hits[-1])


def positions(frame) -> np.ndarray:
    return np.array([[a.x, a.y, a.z] for a in frame.atoms], dtype=float)


def tangent(frames, k: int) -> np.ndarray:
    if k <= 0 or k >= len(frames) - 1:
        raise ValueError(
            f"peak at image {k} of {len(frames)} is an endpoint: the band "
            "did not resolve a barrier")
    delta = positions(frames[k + 1]) - positions(frames[k - 1])
    norm = np.linalg.norm(delta)
    if not np.isfinite(norm) or norm <= 0.0:
        raise ValueError("neighbouring images coincide; tangent undefined")
    return delta / norm


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--band", type=pathlib.Path, required=True,
                    help="multi-frame con written by the loose band")
    ap.add_argument("--band-log", type=pathlib.Path, required=True,
                    help="gprn stdout, read for the max-energy image index")
    ap.add_argument("--pos", type=pathlib.Path, required=True)
    ap.add_argument("--direction", type=pathlib.Path, required=True)
    ap.add_argument("--report", type=pathlib.Path, required=True)
    a = ap.parse_args()

    frames = rc.read_all_frames(str(a.band))
    if len(frames) < 3:
        print(f"band has {len(frames)} images; need at least 3",
              file=sys.stderr)
        return 1

    k = peak_index(a.band_log.read_text())
    if k >= len(frames):
        print(f"reported peak {k} past the {len(frames)} images written",
              file=sys.stderr)
        return 1

    tau = tangent(frames, k)

    a.pos.parent.mkdir(parents=True, exist_ok=True)
    frames[k].write_con(str(a.pos))
    with open(a.direction, "w") as fh:
        for row in tau:
            fh.write(f"{row[0]:.10e} {row[1]:.10e} {row[2]:.10e}\n")

    import json
    # The band that places the guess is bought with oracle calls, and a
    # single-ended cost quoted without them prices only the refinement.
    # Carry it forward so the cell can report both halves.
    log_text = a.band_log.read_text()
    band_calls = None
    m = re.findall(r"Oracle calls:\s+(\d+)", log_text)
    if m:
        band_calls = int(m[-1])
    # Last climbing-image true force: the handoff cut the band was
    # asked to reach. A dimer started far above that cut is a
    # different method.
    fmax_hits = re.findall(r"ci_true_Fmax=([0-9.eE+-]+)", log_text)
    band_fmax = float(fmax_hits[-1]) if fmax_hits else None
    a.report.write_text(json.dumps({
        "peak_image": k,
        "n_images": len(frames),
        "natoms": len(frames[k].atoms),
        "tangent_norm": 1.0,
        "band_calls": band_calls,
        "band_ci_true_fmax": band_fmax,
    }, indent=1) + "\n")
    print(f"peak image {k} of {len(frames)}, {len(frames[k].atoms)} atoms")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
