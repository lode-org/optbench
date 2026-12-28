"""Band-peak handoff and oracle counts for the molecular GPRidge engine.

Taken from the gpridge_repro native campaign helpers.
"""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

def h5_values(path, dataset):
    proc = subprocess.run(
        ["h5dump", "-d", dataset, "-m", "%.17g", "-y", "-w", "0", str(path)],
        capture_output=True,
        text=True,
        check=True,
    )
    match = re.search(r"DATA \{(.*?)\}", proc.stdout, re.S)
    if not match:
        raise ValueError(f"missing data in {dataset}")
    return np.array([float(x) for x in match[1].split(",") if x.strip()])


CON_POSITIONS = Path(__file__).resolve().parent / "con_positions.py"


def write_positions(template, positions, destination):
    """Preserve CON species order and fixed-atom flags for orientation rows."""
    rows = np.asarray(positions, dtype=float).reshape(-1, 3).tolist()
    proc = subprocess.run(
        [sys.executable, str(CON_POSITIONS), str(template), str(destination)],
        input=json.dumps(rows),
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise ValueError(proc.stderr.strip().splitlines()[-1] if proc.stderr.strip()
                         else f"con_positions.py failed with exit {proc.returncode}")


def _read_con_frames(con_path):
    """Parse CON frames, skipping optional Forces/Velocities sections."""
    lines = Path(con_path).read_text(encoding="utf-8").splitlines()
    positions_list = []
    energies_list = []
    i = 0
    n = len(lines)
    while i < n and any(l.strip() for l in lines[i:]):
        if i + 9 > n:
            raise ValueError(f"truncated CON frame header at line {i} in {con_path}")
        meta_line = lines[i + 1].strip()
        energy = None
        if meta_line.startswith("{"):
            try:
                meta = json.loads(meta_line)
                if "energy" in meta and meta["energy"] is not None:
                    energy = float(meta["energy"])
            except json.JSONDecodeError:
                pass
        n_types = int(lines[i + 6].split()[0])
        counts = [int(tok) for tok in lines[i + 7].split()[:n_types]]
        if len(counts) != n_types:
            raise ValueError(f"malformed component counts at line {i + 7} in {con_path}")
        i += 9
        coords = []
        for count in counts:
            if i + 2 + count > n:
                raise ValueError(f"truncated coordinate block at line {i} in {con_path}")
            i += 2
            for _ in range(count):
                parts = lines[i].split()
                coords.extend((float(parts[0]), float(parts[1]), float(parts[2])))
                i += 1
        while i < n:
            j = i
            while j < n and not lines[j].strip():
                j += 1
            if (
                j + 1 < n
                and " of Component " in lines[j + 1]
                and not lines[j + 1].lstrip().startswith("Coordinates ")
            ):
                i = j
                for count in counts:
                    i += 2 + count
            else:
                break
        positions_list.append(np.asarray(coords, dtype=float))
        energies_list.append(energy)
    return positions_list, energies_list


def _read_band_con(con_path):
    """``_read_con_frames`` for a band, which has at least two frames."""
    positions_list, energies_list = _read_con_frames(con_path)
    if len(positions_list) < 2:
        raise ValueError(f"CON band at {con_path} has fewer than two frames")
    return positions_list, energies_list


def _band_h5_layout(h5_path):
    if not Path(h5_path).is_file():
        return "con"
    top = subprocess.run(
        ["h5ls", str(h5_path)],
        capture_output=True, text=True, check=True,
    ).stdout.split()
    if "path" in top:
        return "path"
    if "converged" in top:
        return "converged"
    return "trace"


def band_endpoint_floor(band):
    h5_path = band / "band.h5"
    layout = _band_h5_layout(h5_path)
    if layout == "path":
        all_energies = h5_values(h5_path, "/path/energies")
        if len(all_energies) < 2:
            raise ValueError("band has fewer than two converged images")
        energies = [float(all_energies[0]), float(all_energies[-1])]
    elif layout == "converged":
        groups = subprocess.run(
            ["h5ls", f"{h5_path}/converged"],
            capture_output=True, text=True, check=True,
        ).stdout.split()
        images = sorted(int(name) for name in groups if name.isdigit())
        if len(images) < 2:
            raise ValueError("band has fewer than two converged images")
        energies = [h5_values(h5_path, f"/converged/{i}/energy")[0]
                    for i in (images[0], images[-1])]
    else:
        _, con_energies = _read_band_con(band / "band.con")
        if con_energies[0] is not None and con_energies[-1] is not None:
            energies = [float(con_energies[0]), float(con_energies[-1])]
        else:
            trace_groups = subprocess.run(
                ["h5ls", f"{h5_path}/trace"],
                capture_output=True, text=True, check=True,
            ).stdout.split()
            steps = sorted(int(name) for name in trace_groups if name.isdigit())
            if not steps:
                raise ValueError(
                    f"band.h5 at {h5_path} has neither /path, /converged, nor trace steps"
                )
            all_energies = h5_values(h5_path, f"/trace/{steps[-1]}/energies")
            energies = [float(all_energies[0]), float(all_energies[-1])]
    if not all(np.isfinite(energies)):
        raise ValueError("band endpoint energies are nonfinite")
    return float(max(energies))


def band_peak(band, template, destination):
    text = (band / "gprn.log").read_text()
    hits = re.findall(r"Max-energy image index:\s*(\d+)", text)
    if not hits or int(hits[-1]) == 0:
        raise ValueError("band does not report an interior maximum")
    peak = int(hits[-1])
    h5_path = band / "band.h5"
    layout = _band_h5_layout(h5_path)
    if layout == "path":
        n_images = len(h5_values(h5_path, "/path/energies"))
        images = h5_values(h5_path, "/path/images").reshape(n_images, -1)
        position = images[peak]
        left = images[peak - 1]
        right = images[peak + 1]
    elif layout == "converged":
        position = h5_values(h5_path, f"/converged/{peak}/positions")
        left = h5_values(h5_path, f"/converged/{peak - 1}/positions")
        right = h5_values(h5_path, f"/converged/{peak + 1}/positions")
    else:
        positions, _ = _read_band_con(band / "band.con")
        position = positions[peak]
        left = positions[peak - 1]
        right = positions[peak + 1]
    if not np.isfinite(position).all():
        raise ValueError("band peak positions are nonfinite")
    tangent = right - left
    norm = np.linalg.norm(tangent)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("band peak has no finite tangent")
    write_positions(template, position.reshape(-1, 3), destination / "pos.con")
    np.savetxt(
        destination / "direction.dat", (tangent / norm).reshape(-1, 3), fmt="%.17g"
    )
    return peak


def dimer_calls_complete(text, *, require_total=False, returncode=0):
    if re.search(r"^Oracle calls \(dimer total\):\s*\d+\s*$", text, re.M):
        return True
    # A force-converged phase can be refused by the external stencil and
    # followed by another search. Only the driver total closes that count.
    if require_total or returncode not in (0, 2):
        return False
    return bool(re.search(
        r"Final convergence obtained[^\n]*(?:"
        r"total number of image evaluations:\s*\d+|\(\d+ image evaluations\))",
        text,
    ))


def partial_ocineb_calls(text):
    """Lower bound from disjoint band attempts and measured dimer bursts."""
    restarts = refinements = band = bursts = active_burst = 0
    observed = False
    for line in text.splitlines():
        if line.startswith("[gprn] restart "):
            restarts += refinements + band
            refinements = band = 0
        elif match := re.search(r"^\[ocineb\] attempt \d+.*\bcalls=(\d+)", line):
            # Refinement summaries include the preceding coarse bands.
            refinements = max(refinements + band, int(match[1]))
            band = 0
            observed = True
        elif match := re.search(r"^\[ocineb\] burst:.*\boracle\+=(\d+)", line):
            # The completed burst count subsumes its progress checkpoints.
            bursts += int(match[1])
            active_burst = 0
            observed = True
        elif match := re.search(
            r"^\[(?:gp_)?(?:oie|aie)\].*\boracle_calls=(\d+)", line
        ):
            band = max(band, int(match[1]))
            observed = True
        elif line.startswith(("Outer relaxation iteration:", "[dimer-oracle]")):
            if match := re.search(r"\boracle_calls=(\d+)", line):
                active_burst = max(active_burst, int(match[1]))
                observed = True
        elif match := re.search(
            r"total number of image evaluations:\s*(\d+)|\((\d+) image evaluations\)",
            line,
        ):
            active_burst = max(active_burst, int(match[1] or match[2]))
            observed = True
    return restarts + refinements + band + bursts + active_burst if observed else None


def oracle_calls(text, program="gprn"):
    terminal = (r"Oracle calls \(dimer total\):\s*(\d+)"
                if program == "gprd" else
                r"Oracle calls \(to convergence\):\s*(\d+)")
    hits = re.findall(terminal, text)
    if hits:
        return int(hits[-1])
    partial = [int(value) for value in re.findall(r"oracle_calls=(\d+)", text)]
    if program == "gprn":
        counted = partial_ocineb_calls(text)
        if counted is not None:
            partial.append(counted)
    if program == "gprd":
        hits = re.findall(
            r"total number of image evaluations:\s*(\d+)|\((\d+) image evaluations\)",
            text,
        )
        partial.extend(int(next(value for value in hit if value)) for hit in hits)
    return max(partial) if partial else None


