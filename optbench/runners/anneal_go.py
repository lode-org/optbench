"""Anneal cluster search on the harness global-optimisation potentials.

``cluster_search`` is the point-set driver. It ships with
``recommended=True``, so ``Config.recommended`` is the default class.
``Config.communicating`` sets ``communicating=True`` and is adjusted.
Binary Lennard-Jones passes a species label and a diameter per atom.
Rigid TIP4P uses the stock water-site presets. The archived angle-axis
file is centres followed by rotations, and that block is the start.
``optbench.tip4p`` uses the passive angle-axis map, so the rotation
half is negated on the way into the harness and on the gradient that
comes back. The harness call uses ``optbench.tip4p_fast.evaluate``.
The native kernel handles that call when the check matches
``optbench.tip4p.tip4p``. The Python potential handles that call when
the check fails.

Quenches go through the rgmin crate this anneal pin links. Energy and
gradient at the same coordinates are one harness call, the same counter
a GMIN row uses. A start stops when the energy is inside the problem
bound or the harness count reaches the problem cap. TIP4P-20 also stops
at a 14400 s wall. A finite TIP4P-20 stop under the 200000000 call cap
at that wall is stored with success false and failure wall, and PAR-2
charges 400000000.

The random seed follows the GMIN basin-hopping template for that
problem when one exists. Lennard-Jones 98 emits no seed and does not
recenter the coordinates. The other Lennard-Jones problems use
20261018 plus the start index and recenter. Binary Lennard-Jones and
TIP4P have no row in that series, so they use 20261018 plus the index.
"""

from __future__ import annotations

import json
import math
import os
import platform
import subprocess
import tarfile
import time
import tomllib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import unquote, urlparse

import numpy as np

from optbench.counter import CountedPotential
from optbench.globalopt import energy_tolerance, force_cap, judge_globalopt, reference_energy
from optbench.potentials import binary_lennard_jones, lennard_jones
from optbench.score import half_even, score_v2
from optbench.tip4p import reference_sites
from optbench.tip4p_fast import evaluate as tip4p_energy, record_fields
from optbench.v2 import collect_provenance

ANNEAL_VERSION = "0.12.0"
ANNEAL_COMMIT = "15ab3c27342e08fb532b8fc379277f26a25ed643"
RGMIN_VERSION = "0.5.2"
SEED_BASE = 20261018
BUDGET_FACTOR = 3
CODE_ID = "anneal-15ab3c27"
TIP4P20_WALL_S = 14400.0


class SearchStop(KeyboardInterrupt):
    """Stop ``cluster_search``.

    A ``KeyboardInterrupt`` from a callback ends the walk.
    """


def preset_flags(name: str) -> dict[str, bool]:
    """Flags for one stock preset.

    ``recommended`` matches the shipped default of ``cluster_search``.
    ``communicating`` sets ``communicating=True`` and is adjusted.
    ``recommended=False`` selects ``Config.for_cluster``. ``derived=True``
    selects ``Config.derived``. Neither of those two is a ranked row.
    """
    if name == "recommended":
        return {"recommended": True, "derived": False, "communicating": False, "ras": False}
    if name == "communicating":
        return {"recommended": True, "derived": False, "communicating": True, "ras": False}
    raise ValueError(f"unknown anneal preset {name}")


def version_label(preset: str) -> str:
    preset_flags(preset)
    return f"{ANNEAL_VERSION} ({preset})"


def potential_kind(problem: dict) -> str:
    """Potential named on the problem.

    Lennard-Jones 38 leaves the table unset.
    """
    kind = str((problem.get("potential") or {}).get("kind") or "")
    if kind:
        return kind
    return "lennard-jones"


def gmin_scheme(root: Path, problem_id: str) -> dict:
    """Seed and centering from the GMIN basin-hopping template, when that file exists.

    The committed rows ``gmin-02aaf45245af-*`` use this template. A problem
    with no such file keeps the seed base used by the Lennard-Jones rows
    that do publish one.
    """
    scheme = {"seed_base": SEED_BASE, "emit_seed": True, "center": True}
    short = problem_id.split("/", 1)[-1]
    path = root / "templates" / "gmin" / f"{short}-bh.toml"
    if not path.is_file():
        return scheme
    section = tomllib.loads(path.read_text(encoding="utf-8")).get("gmin") or {}
    if "seed" in section:
        scheme["seed_base"] = int(section["seed"])
    if "emit_seed" in section:
        scheme["emit_seed"] = bool(section["emit_seed"])
    if "center" in section:
        scheme["center"] = bool(section["center"])
    return scheme


def start_seed(scheme: dict, index: int) -> int:
    base = int(scheme["seed_base"])
    if not scheme["emit_seed"]:
        return base
    return base + int(index)


def installed_pin() -> str:
    """Commit of the installed anneal package.

    A git URL records ``vcs_info.commit_id``. An editable checkout records
    a file URL, and the commit is that checkout's HEAD. The path is not
    returned.
    """
    import anneal
    from importlib.metadata import distribution

    found = getattr(anneal, "__version__", None)
    if found != ANNEAL_VERSION:
        raise RuntimeError(f"anneal {found} is not {ANNEAL_VERSION}")
    direct = distribution("anneal").read_text("direct_url.json")
    commit = ""
    if direct:
        meta = json.loads(direct)
        commit = str((meta.get("vcs_info") or {}).get("commit_id") or "")
        if not commit and str(meta.get("url") or "").startswith("file:"):
            root = Path(unquote(urlparse(str(meta["url"])).path))
            if (root / ".git").exists():
                try:
                    commit = subprocess.check_output(
                        ["git", "-C", str(root), "rev-parse", "HEAD"],
                        text=True,
                        stderr=subprocess.DEVNULL,
                    ).strip()
                except (subprocess.CalledProcessError, OSError):
                    commit = ""
    if commit != ANNEAL_COMMIT:
        raise RuntimeError(f"anneal {found} commit {commit or 'unknown'} is not {ANNEAL_COMMIT}")
    return commit


def _cpu_model() -> str:
    """CPU model name.

    ``asv.util.get_cpu_info`` when that helper imports.
    """
    try:
        from asv.util import get_cpu_info

        return str(get_cpu_info())
    except Exception:
        pass
    try:
        for line in Path("/proc/cpuinfo").read_text(encoding="utf-8", errors="replace").splitlines():
            if line.lower().startswith("model name"):
                return line.split(":", 1)[1].strip()
    except OSError:
        return ""
    return ""


def _rustc_version() -> str:
    try:
        done = subprocess.run(
            ["rustc", "--version"],
            check=False,
            capture_output=True,
            text=True,
        )
    except OSError:
        return ""
    if done.returncode != 0:
        return ""
    return done.stdout.strip()


def host_fields() -> dict[str, str]:
    """CPU model and CPU count, plus the OS and the compiler.

    No hostname and no machine id.
    """
    fields = {
        "os": f"{platform.system()} {platform.release()}",
        "arch": platform.machine(),
        "cpu": _cpu_model(),
        "num_cpu": str(os.cpu_count() or 0),
        "compiler": platform.python_compiler(),
    }
    rustc = _rustc_version()
    if rustc:
        fields["rustc"] = rustc
    return fields


def _center(pos: np.ndarray) -> np.ndarray:
    return np.asarray(pos, dtype=np.float64) - np.mean(pos, axis=0)


def _numeric_paths(dest: Path, suffix: str) -> list[Path]:
    found: list[tuple[int, Path]] = []
    for path in dest.rglob(f"*{suffix}"):
        if path.is_file() and path.stem.isdigit():
            found.append((int(path.stem), path))
    found.sort()
    return [path for _index, path in found]


def _extract(archive: Path, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    marker = dest / ".extracted"
    if marker.is_file():
        return
    with tarfile.open(archive) as packed:
        packed.extractall(dest, filter="data")
    marker.write_text(archive.name, encoding="utf-8")


def _read_binary_con(text: str) -> tuple[np.ndarray, list[str]]:
    """Positions and species symbols from a two-component eOn ``.con`` file."""
    lines = text.splitlines()
    positions: list[list[float]] = []
    symbols: list[str] = []
    index = 0
    while index < len(lines):
        if not lines[index].startswith("Coordinates of Component"):
            index += 1
            continue
        symbol_at = index - 1
        while symbol_at >= 0 and not lines[symbol_at].strip():
            symbol_at -= 1
        if symbol_at < 0:
            raise ValueError("con component has no species symbol")
        symbol = lines[symbol_at].strip()
        index += 1
        count = 0
        while index < len(lines):
            parts = lines[index].split()
            if len(parts) < 3:
                break
            try:
                positions.append([float(parts[0]), float(parts[1]), float(parts[2])])
            except ValueError:
                break
            count += 1
            index += 1
        symbols.extend([symbol] * count)
    if not positions:
        raise ValueError("con file has no coordinates")
    return np.asarray(positions, dtype=np.float64), symbols


def _species_arrays(problem: dict, symbols: list[str]) -> tuple[list[int], list[float]]:
    potential = problem.get("potential") or {}
    symbol_a = str(potential.get("symbol_A") or "C").upper()
    symbol_b = str(potential.get("symbol_B") or "H").upper()
    sigma_a = float(potential.get("sigma_AA") or 1.0)
    sigma_b = float(potential.get("sigma_BB") or 1.3)
    species: list[int] = []
    sigmas: list[float] = []
    for symbol in symbols:
        label = symbol.upper()
        if label == symbol_a:
            species.append(0)
            sigmas.append(sigma_a)
        elif label == symbol_b:
            species.append(1)
            sigmas.append(sigma_b)
        else:
            raise ValueError(f"unknown binary species {symbol}")
    n_a = int(potential.get("n_A") or 0)
    n_b = int(potential.get("n_B") or 0)
    if n_a and species.count(0) != n_a:
        raise ValueError(f"expected {n_a} atoms of {symbol_a}")
    if n_b and species.count(1) != n_b:
        raise ValueError(f"expected {n_b} atoms of {symbol_b}")
    return species, sigmas


def _read_aa(text: str) -> np.ndarray:
    values = []
    for line in text.splitlines():
        for part in line.split():
            values.append(float(part))
    coords = np.asarray(values, dtype=np.float64)
    if coords.size == 0 or coords.size % 6 != 0:
        raise ValueError("angle-axis file is not 6 numbers per body")
    return coords


def block_to_interleaved(flat: np.ndarray) -> np.ndarray:
    """Centres followed by rotations become GMIN ``(centre, rotation)`` rows."""
    values = np.asarray(flat, dtype=np.float64).reshape(-1)
    count = values.size // 6
    centres = values[: 3 * count].reshape(count, 3)
    axes = values[3 * count :].reshape(count, 3)
    return np.concatenate([centres, axes], axis=1).reshape(-1)


def _negate_rotations(flat: np.ndarray) -> np.ndarray:
    """Flip the rotation half of a block state.

    The map is its own inverse.
    """
    values = np.array(np.asarray(flat, dtype=np.float64).reshape(-1), copy=True)
    values[values.size // 2 :] *= -1.0
    return values


def load_frames(root: Path, problem: dict, work: Path) -> list[dict]:
    """Archived starts in the same order the GMIN loader uses for Lennard-Jones."""
    from optbench.campaign import geometry_archive

    kind = potential_kind(problem)
    scheme = gmin_scheme(root, str(problem["id"]))
    center = bool(scheme["center"])
    if kind == "tip4p":
        center = False
    if kind == "lennard-jones":
        from optbench.runners.gmin_go import load_geometries as gmin_load

        loaded = gmin_load(root, problem, work, center=center)
        return [
            {"label": label, "coords": pos, "kind": kind, "species": None, "sigmas": None}
            for label, pos in loaded
        ]
    archive = geometry_archive(root, problem)
    dest = work / "geometries" / str(problem["id"]).replace("/", "-")
    _extract(archive, dest)
    suffix = ".aa" if kind == "tip4p" else ".con"
    paths = _numeric_paths(dest, suffix)
    expected = (problem.get("sample") or {}).get("starts")
    if expected is not None and len(paths) != int(expected):
        raise ValueError(f"{problem['id']} expected {expected} starts, found {len(paths)}")
    if not paths:
        raise FileNotFoundError(f"{archive} has no {suffix} starts")
    frames = []
    for path in paths:
        text = path.read_text(encoding="utf-8", errors="replace")
        if kind == "tip4p":
            coords = _read_aa(text)
            species = None
            sigmas = None
        elif kind == "binary-lennard-jones":
            coords, symbols = _read_binary_con(text)
            species, sigmas = _species_arrays(problem, symbols)
            if center:
                coords = _center(coords)
        else:
            raise ValueError(f"unsupported potential {kind}")
        frames.append(
            {
                "label": path.stem,
                "coords": coords,
                "kind": kind,
                "species": species,
                "sigmas": sigmas,
            }
        )
    return frames


def bind_potential(evaluate, cap: int, target: float, wall_s: float | None = None):
    """Harness-counted energy and gradient callables for one start.

    ``wall_s`` is the per-start clock in seconds. It is set for TIP4P-20
    and left unset for every other problem.
    """
    potential = CountedPotential(evaluate)
    started = time.monotonic()
    state = {
        "seen": 0,
        "obj_calls": 0,
        "grad_calls": 0,
        "best_energy": math.inf,
        "hit": False,
        "cap_hit": False,
        "wall_hit": False,
        "stop": False,
    }

    def _touch(values, kind: str) -> tuple[float, np.ndarray]:
        if kind == "obj":
            state["obj_calls"] += 1
        else:
            state["grad_calls"] += 1
        before = potential.calls
        flat = np.asarray(values, dtype=np.float64).reshape(-1)
        energy, gradient = potential.energy_forces(flat)
        fresh = potential.calls > before
        if fresh:
            state["seen"] += 1
            if math.isfinite(energy) and float(energy) < state["best_energy"]:
                state["best_energy"] = float(energy)
        if math.isfinite(energy) and float(energy) <= target and potential.calls < cap:
            state["hit"] = True
            state["stop"] = True
            raise SearchStop()
        if potential.calls >= cap:
            state["cap_hit"] = True
            state["stop"] = True
            raise SearchStop()
        if wall_s is not None and (time.monotonic() - started) >= float(wall_s):
            state["wall_hit"] = True
            state["stop"] = True
            raise SearchStop()
        return float(energy), np.asarray(gradient, dtype=np.float64)

    def objective(values):
        energy, _gradient = _touch(values, "obj")
        return energy

    def gradient(values):
        _energy, grad = _touch(values, "grad")
        return grad

    return potential, state, objective, gradient


def _evaluate_factory(job: dict):
    kind = str(job["kind"])
    if kind == "lennard-jones":
        return lennard_jones
    if kind == "binary-lennard-jones":
        species = list(job["species"])
        potential = job["potential"]

        def evaluate(coords, species=species, potential=potential):
            return binary_lennard_jones(
                coords,
                species,
                sigma_aa=float(potential["sigma_aa"]),
                sigma_bb=float(potential["sigma_bb"]),
                epsilon_aa=float(potential["epsilon_aa"]),
                epsilon_bb=float(potential["epsilon_bb"]),
                epsilon_ab=float(potential["epsilon_ab"]),
                cutoff=potential.get("cutoff"),
            )

        return evaluate
    if kind == "tip4p":

        def evaluate(coords):
            state = np.asarray(coords, dtype=np.float64).reshape(-1)
            interleaved = block_to_interleaved(_negate_rotations(state))
            energy, gradient = tip4p_energy(interleaved)
            count = state.size // 6
            laid = np.asarray(gradient, dtype=np.float64).reshape(count, 6)
            block = np.concatenate([laid[:, :3].reshape(-1), laid[:, 3:].reshape(-1)])
            return float(energy), _negate_rotations(block)

        return evaluate
    raise ValueError(f"unsupported potential {kind}")


def _search_kwargs(job: dict) -> dict:
    flags = preset_flags(str(job["preset"]))
    kwargs = {
        "recommended": flags["recommended"],
        "derived": flags["derived"],
        "communicating": flags["communicating"],
        "ras": flags["ras"],
        "start": np.asarray(job["start_coords"], dtype=np.float64).reshape(-1),
        "target": float(job["target"]),
    }
    if job["kind"] == "binary-lennard-jones":
        kwargs["species"] = [int(value) for value in job["species"]]
        kwargs["sigmas"] = [float(value) for value in job["sigmas"]]
    elif job["kind"] == "tip4p":
        kwargs["water_sites"] = np.asarray(job["water_sites"], dtype=np.float64)
        kwargs["layout"] = "block"
    return kwargs


def search_start(job: dict) -> dict:
    """One archived start."""
    from anneal import cluster_search

    coords = np.asarray(job["start_coords"], dtype=np.float64).reshape(-1)
    cap = int(job["cap"])
    evaluate = _evaluate_factory(job)
    wall_s = job.get("wall_s")
    potential, state, objective, gradient = bind_potential(
        evaluate,
        cap,
        float(job["target"]),
        None if wall_s in (None, "") else float(wall_s),
    )
    returned = None
    error = ""
    try:
        returned = cluster_search(
            objective,
            gradient,
            int(job["n"]),
            int(job["budget"]),
            int(job["seed"]),
            **_search_kwargs(job),
        )
    except KeyboardInterrupt:
        if not state["stop"]:
            raise
    except Exception as exc:
        error = f"{exc.__class__.__name__}: {exc}"
    energy = state["best_energy"]
    if not math.isfinite(energy):
        energy = None
    judged = judge_globalopt(
        energy,
        potential.calls,
        reference=float(job["reference"]),
        tolerance=float(job["tolerance"]),
        cap=cap,
        wall=bool(state["wall_hit"]),
    )
    if error:
        judged = {
            "success": False,
            "failure": "crash",
            "reasons": ["crash"],
            "energy": judged["energy"],
            "force_calls": float(potential.calls),
        }
    profile = {
        "obj_calls": int(state["obj_calls"]),
        "grad_calls": int(state["grad_calls"]),
    }
    if returned is not None:
        profile["hops"] = int(returned.get("hops") or 0)
        if returned.get("spent") is not None:
            profile["spent"] = int(returned["spent"])
    row = {
        "index": int(job["index"]),
        "start": str(job["start"]),
        "seed": int(job["seed"]),
        "force_calls": int(potential.calls),
        "success": bool(judged["success"]),
        "failure": judged["failure"],
        "reasons": judged["reasons"],
        "energy": judged["energy"],
        "counter": "harness",
        "preset": str(job["preset"]),
        "profile": profile,
        "error": error,
    }
    if str(job["kind"]) == "tip4p":
        row.update(record_fields())
    return row


def _format_field(value: object) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if value.is_integer():
            return str(int(value))
        return f"{value:.12g}"
    return str(value)


def _read_done(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.strip():
            rows.append(json.loads(line))
    return rows


def _atomic_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    os.replace(temporary, path)


def _dat(summary: dict, template: dict, metrics: dict, host: dict, partial: bool) -> str:
    rows = {
        "force_calls": summary.get("force_calls"),
        "force_calls_min": summary.get("force_calls_min"),
        "force_calls_max": summary.get("force_calls_max"),
        "nfailed": summary.get("nfailed"),
        # median is the PAR-2 median, the same value as par2_median.
        "median": metrics.get("median"),
        "code": template.get("code"),
        "code_version": template.get("code_version"),
        "commit": template.get("commit"),
        "algorithm": template.get("algorithm"),
        "template": template["id"],
        "tuning": template.get("tuning", ""),
        "problem": template.get("problem"),
        "counter": "harness",
        "par2_mean": metrics.get("par2_mean"),
        "par2_median": metrics.get("median"),
        "par2_median_low": metrics.get("median_low"),
        "par2_median_high": metrics.get("median_high"),
        "rate_low": metrics.get("rate_low"),
        "rate_high": metrics.get("rate_high"),
        "v2_nfailed": metrics.get("nfailed"),
        "v2_successes": metrics.get("successes"),
        "n": metrics.get("n"),
        "energy_min": summary.get("energy_min"),
        "energy_max": summary.get("energy_max"),
        "cap": summary.get("cap"),
        "preset": summary.get("preset"),
        "seed_base": summary.get("seed_base"),
        "emit_seed": summary.get("emit_seed"),
        "rgmin_version": RGMIN_VERSION,
        "cpu": host.get("cpu"),
        "num_cpu": host.get("num_cpu"),
        "os": host.get("os"),
        "compiler": host.get("compiler"),
        "rustc": host.get("rustc"),
        "numpy": summary.get("numpy"),
        "kernel_sha256": summary.get("kernel_sha256"),
    }
    if partial:
        rows["partial"] = True
        rows["partial_reason"] = summary.get("partial_reason")
    lines = [
        "# counter harness. One force call is one energy and gradient at the same coordinates.",
        "# cluster_search quenches through rgmin " + RGMIN_VERSION + ", the crate this anneal pin links.",
        "# A start succeeds inside the problem energy bound and under the problem cap.",
    ]
    note = str(template.get("note") or "").strip()
    if note:
        lines.append("# " + note.replace("\n", " "))
    for key, value in rows.items():
        if value is None or value == "":
            continue
        lines.append(f"{key} {_format_field(value)}")
    return "\n".join(lines) + "\n"


def _write_result(
    output: Path,
    problem: dict,
    template: dict,
    records: list[dict],
    *,
    scheme: dict,
    kind: str,
    host: dict,
    full: int,
) -> dict:
    from optbench.campaign import write_starts

    cap = force_cap(problem)
    ordered = sorted(records, key=lambda row: int(row["index"]))
    public = []
    for row in ordered:
        copied = dict(row)
        copied.pop("index", None)
        public.append(copied)
    calls = [int(row["force_calls"]) for row in public]
    successes = [row for row in public if row["success"]]
    energies = [float(row["energy"]) for row in public if row.get("energy") is not None]
    if successes:
        mean_calls = half_even(sum(int(row["force_calls"]) for row in successes) / len(successes))
    else:
        mean_calls = half_even(sum(calls) / len(calls))
    partial = len(public) != int(full)
    summary = {
        "force_calls": mean_calls,
        "force_calls_min": min(calls),
        "force_calls_max": max(calls),
        "nfailed": sum(1 for row in public if not row["success"]),
        "energy_min": min(energies) if energies else None,
        "energy_max": max(energies) if energies else None,
        "cap": cap,
        "preset": str(template.get("preset") or ""),
        "seed_base": int(scheme["seed_base"]),
        "emit_seed": bool(scheme["emit_seed"]),
        "partial_reason": f"scored {len(public)} of {full} starts",
    }
    if kind == "tip4p":
        for key in ("numpy", "kernel_sha256"):
            values = {str(row.get(key) or "") for row in public}
            values.discard("")
            if len(values) == 1:
                summary[key] = values.pop()
    scored = [
        {
            "force_calls": row["force_calls"],
            "success": row["success"],
            "failure": row["failure"],
            "reasons": row.get("reasons") or [],
        }
        for row in public
    ]
    metrics = score_v2(scored, cap)
    parameters = {
        "preset": str(template.get("preset") or ""),
        "cap": cap,
        "reference_energy": reference_energy(problem),
        "tolerance": energy_tolerance(problem),
        "seed_base": int(scheme["seed_base"]),
        "emit_seed": bool(scheme["emit_seed"]),
        "potential": kind,
        "centered": bool(scheme["center"]) and kind != "tip4p",
        "rgmin_version": RGMIN_VERSION,
        "budget_factor": BUDGET_FACTOR,
        "anneal_commit": ANNEAL_COMMIT,
    }
    if kind == "lennard-jones":
        parameters.update({"epsilon": 1.0, "sigma": 1.0, "cutoff": 40.0})
    elif kind == "binary-lennard-jones":
        potential = problem.get("potential") or {}
        parameters.update(
            {
                "n_A": int(potential.get("n_A") or 0),
                "n_B": int(potential.get("n_B") or 0),
                "sigma_AA": float(potential.get("sigma_AA") or 1.0),
                "sigma_BB": float(potential.get("sigma_BB") or 1.3),
                "epsilon_AA": float(potential.get("epsilon_AA") or 1.0),
                "epsilon_BB": float(potential.get("epsilon_BB") or 1.0),
                "epsilon_AB": float(potential.get("epsilon_AB") or 1.0),
            }
        )
    elif kind == "tip4p":
        parameters.update({"rigid": True, "layout": "block", "bodies": "water_sites"})
    provenance = collect_provenance(
        code=str(template.get("code", CODE_ID)),
        code_version=str(template.get("code_version", "")),
        commit=str(template.get("commit", "")),
        parameters=parameters,
    )
    provenance["machine"].update(host)
    document = {
        "schema": "optbench.result/v2",
        "status": "partial" if partial else "measured",
        "problem": problem["id"],
        "scoring": problem["scoring"]["v2"]["version"],
        "par_factor": 2,
        "bootstrap_resamples": 2000,
        "bootstrap_seed": 20261015,
        "note": "The problem energy bound is the success rule. The harness counter is the call count.",
        "runs": [
            {
                "problem": problem["id"],
                "entry": output.stem,
                "code": template.get("code"),
                "code_version": template.get("code_version"),
                "commit": template.get("commit"),
                "algorithm": template.get("algorithm"),
                "template": template["id"],
                "tuning": template.get("tuning", ""),
                "cap": cap,
                "present_source": True,
                "provenance": provenance,
                "parameters": parameters,
                "metrics": metrics,
                "starts": public,
            }
        ],
    }
    _atomic_text(output, _dat(summary, template, metrics, host, partial))
    starts_path = output.with_suffix(".starts.jsonl")
    write_starts(starts_path, public)
    _atomic_text(
        output.with_suffix(".v2.json"),
        json.dumps(document, indent=2, sort_keys=True) + "\n",
    )
    summary["problem"] = problem["id"]
    summary["template"] = template["id"]
    summary["starts"] = len(public)
    summary["par2_mean"] = metrics["par2_mean"]
    summary["nfailed"] = metrics["nfailed"]
    summary["successes"] = metrics["successes"]
    summary["partial"] = partial
    return summary


def _potential_block(problem: dict, kind: str) -> dict:
    if kind != "binary-lennard-jones":
        return {}
    potential = problem.get("potential") or {}
    return {
        "sigma_aa": float(potential.get("sigma_AA") or 1.0),
        "sigma_bb": float(potential.get("sigma_BB") or 1.3),
        "epsilon_aa": float(potential.get("epsilon_AA") or 1.0),
        "epsilon_bb": float(potential.get("epsilon_BB") or 1.0),
        "epsilon_ab": float(potential.get("epsilon_AB") or 1.0),
        "cutoff": potential.get("cutoff"),
    }


def run_template(
    root: Path,
    problem: dict,
    template: dict,
    *,
    geometries: Path | None,
    output: Path,
    workers: int,
    work: Path | None,
    limit: int = 0,
    resume: bool = False,
) -> dict:
    del geometries
    stated = template.get("problem")
    if stated and stated != problem["id"]:
        raise ValueError(f"{template['id']} belongs to {stated}")
    if template.get("commit") != ANNEAL_COMMIT:
        raise RuntimeError(f"{template['id']} commit is not anneal {ANNEAL_COMMIT}")
    if template.get("code_version") != version_label(str(template.get("preset") or "")):
        raise RuntimeError(f"{template['id']} version is not the preset label")
    preset_flags(str(template.get("preset") or ""))
    cap = force_cap(problem)
    if template.get("failure_cap") not in (None, "") and int(template["failure_cap"]) != cap:
        raise ValueError(f"{template['id']} failure_cap is not the problem cap")
    kind = potential_kind(problem)
    scheme = gmin_scheme(root, str(problem["id"]))
    reference = reference_energy(problem)
    tolerance = energy_tolerance(problem)
    target = reference + tolerance
    scratch = work or output.parent / f".work-{output.stem}"
    scratch.mkdir(parents=True, exist_ok=True)
    frames = load_frames(root, problem, scratch)
    full = int((problem.get("sample") or {}).get("starts") or len(frames))
    if limit > 0:
        frames = frames[: int(limit)]
    done_path = output.with_suffix(".starts.jsonl")
    if not resume and done_path.is_file():
        done_path.unlink()
    done = {str(row["start"]): row for row in _read_done(done_path)}
    water = reference_sites()[:3] if kind == "tip4p" else None
    potential_block = _potential_block(problem, kind)
    jobs = []
    records = []
    for index, frame in enumerate(frames):
        label = str(frame["label"])
        if label in done:
            row = dict(done[label])
            row["index"] = index
            records.append(row)
            continue
        coords = np.asarray(frame["coords"], dtype=np.float64)
        if kind == "tip4p":
            start_coords = coords.reshape(-1)
            count = int(coords.size // 6)
        else:
            start_coords = coords.reshape(-1)
            count = int(coords.shape[0])
        jobs.append(
            {
                "index": index,
                "start": label,
                "start_coords": start_coords.tolist(),
                "n": count,
                "cap": cap,
                "budget": cap * BUDGET_FACTOR,
                "target": target,
                "reference": reference,
                "tolerance": tolerance,
                "seed": start_seed(scheme, index),
                "preset": str(template["preset"]),
                "kind": kind,
                "species": frame["species"],
                "sigmas": frame["sigmas"],
                "potential": potential_block,
                "water_sites": None if water is None else water.reshape(-1).tolist(),
            }
        )
        if str(problem["id"]) == "globalopt/tip4p20":
            jobs[-1]["wall_s"] = TIP4P20_WALL_S
    host = host_fields()
    if jobs:
        os.environ["OMP_NUM_THREADS"] = "1"
        os.environ["OPENBLAS_NUM_THREADS"] = "1"
        os.environ["MKL_NUM_THREADS"] = "1"
        installed_pin()

        def _finish(record: dict) -> None:
            records.append(record)
            _write_result(
                output,
                problem,
                template,
                records,
                scheme=scheme,
                kind=kind,
                host=host,
                full=full,
            )
            print(
                f"{template['id']} {len(records)}/{full} start={record['start']} "
                f"calls={record['force_calls']} energy={record['energy']} success={record['success']}",
                flush=True,
            )

        if workers <= 1:
            for job in jobs:
                _finish(search_start(job))
        else:
            import multiprocessing as mp

            context = mp.get_context("spawn")
            with ProcessPoolExecutor(max_workers=workers, mp_context=context) as pool:
                futures = [pool.submit(search_start, job) for job in jobs]
                for future in as_completed(futures):
                    _finish(future.result())
    if not records:
        raise RuntimeError(f"{template['id']} finished no starts")
    return _write_result(
        output,
        problem,
        template,
        records,
        scheme=scheme,
        kind=kind,
        host=host,
        full=full,
    )
