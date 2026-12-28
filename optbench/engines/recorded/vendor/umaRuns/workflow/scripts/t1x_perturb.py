#!/usr/bin/env python3
"""Seeded Transition1x perturbation holdout for gpridge's single-ended dimer.

The test follows the weak saddle-return checks in Olli-Pekka Koistinen's
early Gaussian-process dimer papers (J. Chem. Phys. 147, 152720, 2017;
J. Chem. Theory Comput. 15, 6738, 2019): start from a known first-order
saddle, displace it, and ask whether a single-ended search comes back.

Transition1x stores ωB97x/6-31G(d) transition states. Those geometries are
not stationary on the engine this repository uses for gpridge, so each
drawn saddle is re-optimised with gpridge's dimer at the published force
tolerance and accepted only when gpridge's first-order certificate passes.
Displacements and the return test use that re-optimised saddle.

Nothing here is tuned per reaction. The force tolerance is the published
campaign value 0.0514221 eV/Å. Displacement sizes are dyadic fractions of
the structure's own median nearest-neighbour distance. Return thresholds
come from that force tolerance and the softest vibrational curvature the
certificate reports. The dimer runs with gpridge's default settings
(``GPDimer.run`` applies ``canonical_dimer_parameters``) on one thread.

The same seed rebuilds the same reaction ids and the same Gaussian
displacement fields. Reaction ids are ``<formula>/<reaction>`` as stored
in Transition1x.h5.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

# Published gpridge / Baker campaign force cut. Shared with the other
# umaRuns drivers; not refit for this holdout.
FORCE_TOLERANCE_EV_PER_A = 0.0514221

# gpridge scripts/validate_saddle.py default Cartesian finite-difference step.
# Geometric identity with a development structure uses this length: two
# distance fingerprints are the same geometry when they differ by at most
# one certificate stencil step. It is not a return-rate cutoff.
IDENTITY_TOLERANCE_A = 0.01

# Dyadic fractions of the median nearest-neighbour distance. The same
# fractions apply to every reaction.
AMPLITUDE_FRACTIONS = (Fraction(1, 16), Fraction(1, 8), Fraction(1, 4))

GPRIDGE_REVISION = "1cc56716bb31fcf2e80b8ee1af3e10f34c3f8693"
GPRIDGE_REPO = "https://github.com/TheochemUI/gpridge.git"

# Figshare file for doi:10.6084/m9.figshare.19614657 (Transition1x.h5).
TRANSITION1X_URL = "https://ndownloader.figshare.com/files/36035789"
TRANSITION1X_SHA256 = (
    "6a20f8a3f49c50d462270d10d4c44ca102e788072e2096a91d70b5a0f598b629"
)

SERIAL_ENV = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
)


def mix_seed(*parts: object) -> int:
    """Stable 64-bit seed. Independent of dict order and of numpy."""
    digest = hashlib.sha256()
    for part in parts:
        digest.update(repr(part).encode())
        digest.update(b"\0")
    return int.from_bytes(digest.digest()[:8], "little")


def rng_for(*parts: object) -> random.Random:
    return random.Random(mix_seed(*parts))


def sample_without_replacement(items: list, count: int, rng: random.Random) -> list:
    """Draw ``count`` items. ``random.Random.randrange`` is MT19937."""
    if count < 0 or count > len(items):
        raise ValueError(f"cannot draw {count} items from a pool of {len(items)}")
    pool = list(items)
    chosen = []
    for _ in range(count):
        index = rng.randrange(len(pool))
        chosen.append(pool.pop(index))
    return chosen


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def dump_json(path: Path, payload) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def frequency_conversion() -> float:
    """cm^-1 per sqrt(eV/Å^2/amu), the factor ``validate_saddle`` uses."""
    from ase.units import _amu, _c, _e

    return float(np.sqrt(_e * 1e20 / _amu) / (2.0 * np.pi * _c * 100.0))


def mw_curvature(frequency_cm_inv: float) -> float:
    """Mass-weighted curvature κ in eV/(Å^2 amu) from a certificate frequency."""
    conversion = frequency_conversion()
    return (float(frequency_cm_inv) / conversion) ** 2


def harmonic_thresholds(frequencies_cm_inv, masses_amu, force_tolerance: float) -> dict:
    """Same-saddle window implied by the force tolerance along the softest mode.

    The certificate's vibrational frequencies are eigenvalues of the
    mass-weighted Hessian. With a single reference mass (the median atomic
    mass) the Cartesian curvature is λ = κ m. A maximum atomic force
    ``force_tolerance`` bounds the Euclidean gradient by sqrt(N) times that
    value, so a step along the softest mode can be at most

        ||ΔR||_2 ≤ sqrt(N) * force_tolerance / λ

    and the atomic RMSD of that step is force_tolerance / λ. The harmonic
    energy of the same step is N * force_tolerance^2 / (2 λ). Both numbers
    are upper bounds, recomputed from the re-optimised saddle. A vanishing
    softest curvature leaves the window undefined: the force tolerance does
    not pin the geometry.
    """
    frequencies = np.asarray(list(frequencies_cm_inv), dtype=float)
    masses = np.asarray(list(masses_amu), dtype=float)
    if frequencies.size == 0 or masses.size == 0 or not np.isfinite(force_tolerance):
        raise ValueError("thresholds need frequencies, masses, and a force tolerance")
    if force_tolerance <= 0 or np.any(masses <= 0):
        raise ValueError("force tolerance and masses must be positive")
    softest = float(np.min(np.abs(frequencies)))
    kappa = mw_curvature(softest)
    mass = float(np.median(masses))
    lam = kappa * mass
    n_atoms = int(masses.size)
    if not lam > 0:
        return {
            "defined": False,
            "softest_frequency_cm_inv": softest,
            "mw_curvature_eV_per_A2_amu": kappa,
            "median_mass_amu": mass,
            "cartesian_curvature_eV_per_A2": lam,
            "rmsd_threshold_A": None,
            "energy_threshold_eV": None,
            "force_tolerance_eV_per_A": float(force_tolerance),
            "n_atoms": n_atoms,
        }
    return {
        "defined": True,
        "softest_frequency_cm_inv": softest,
        "mw_curvature_eV_per_A2_amu": kappa,
        "median_mass_amu": mass,
        "cartesian_curvature_eV_per_A2": lam,
        "rmsd_threshold_A": float(force_tolerance / lam),
        "energy_threshold_eV": float(n_atoms * force_tolerance**2 / (2.0 * lam)),
        "force_tolerance_eV_per_A": float(force_tolerance),
        "n_atoms": n_atoms,
    }


def classify_outcome(
    *,
    converged: bool,
    certificate_pass: bool | None,
    rmsd: float | None,
    energy_difference: float | None,
    rmsd_threshold: float | None,
    energy_threshold: float | None,
) -> str:
    """One of same_saddle, different_saddle, certificate_fail, failed."""
    if not converged:
        return "failed"
    if certificate_pass is not True:
        return "certificate_fail"
    if (
        rmsd is None
        or energy_difference is None
        or rmsd_threshold is None
        or energy_threshold is None
    ):
        return "failed"
    if rmsd <= rmsd_threshold and abs(energy_difference) <= energy_threshold:
        return "same_saddle"
    return "different_saddle"


def kabsch_align(mobile, target):
    """Rotate and translate ``mobile`` onto ``target``. Returns aligned, RMSD."""
    mobile = np.asarray(mobile, dtype=float)
    target = np.asarray(target, dtype=float)
    if mobile.shape != target.shape or mobile.ndim != 2 or mobile.shape[1] != 3:
        raise ValueError("Kabsch needs two (N, 3) arrays of the same shape")
    mobile_shift = mobile.mean(axis=0)
    target_shift = target.mean(axis=0)
    mobile_c = mobile - mobile_shift
    target_c = target - target_shift
    covariance = mobile_c.T @ target_c
    left, _, right = np.linalg.svd(covariance)
    sign = np.sign(np.linalg.det(left @ right))
    if sign == 0:
        sign = 1.0
    rotation = left @ np.diag([1.0, 1.0, sign]) @ right
    aligned = mobile_c @ rotation + target_shift
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - target) ** 2, axis=1))))
    return aligned, rmsd


def aligned_rmsd(mobile, target) -> float:
    return kabsch_align(mobile, target)[1]


def median_nearest_neighbour(positions) -> float:
    """Median, over atoms, of each atom's nearest-neighbour distance."""
    coords = np.asarray(positions, dtype=float)
    if len(coords) < 2:
        raise ValueError("a bond length needs at least two atoms")
    delta = coords[:, None, :] - coords[None, :, :]
    distance = np.sqrt(np.sum(delta**2, axis=-1))
    np.fill_diagonal(distance, np.inf)
    return float(np.median(distance.min(axis=1)))


def distance_fingerprint(positions) -> np.ndarray:
    coords = np.asarray(positions, dtype=float)
    delta = coords[:, None, :] - coords[None, :, :]
    distance = np.sqrt(np.sum(delta**2, axis=-1))
    index = np.triu_indices(len(coords), 1)
    return np.sort(distance[index])


def displace(positions, rng: random.Random, target_rmsd: float) -> np.ndarray:
    """Internal Gaussian kick whose Kabsch RMSD equals ``target_rmsd``.

    The Gaussian field is drawn from ``rng`` (one standard normal per
    Cartesian coordinate). Rigid translation and rotation are removed by
    aligning the kicked geometry back onto the input, and the internal
    remainder is scaled to the requested RMSD. The same ``rng`` stream and
    the same target therefore rebuild the same coordinates.
    """
    coords = np.asarray(positions, dtype=float)
    if target_rmsd <= 0:
        raise ValueError("displacement amplitude must be positive")
    noise = np.array(
        [[rng.gauss(0.0, 1.0) for _ in range(3)] for _ in range(len(coords))]
    )
    aligned, _ = kabsch_align(coords + noise, coords)
    internal = aligned - coords
    internal -= internal.mean(axis=0)
    current = float(np.sqrt(np.mean(np.sum(internal**2, axis=1))))
    if current == 0.0:
        raise RuntimeError("displacement sample was pure rigid motion")
    return coords + internal * (target_rmsd / current)


def _read_xyz_block(text: str) -> tuple[list[str], np.ndarray]:
    lines = [line for line in text.splitlines() if line.strip()]
    count = int(lines[0].split()[0])
    rows = [line.split() for line in lines[2 : 2 + count]]
    symbols = [row[0] for row in rows]
    positions = np.array([[float(value) for value in row[1:4]] for row in rows])
    return symbols, positions


def atomic_numbers(symbols: list[str]) -> list[int]:
    from ase.data import atomic_numbers as table

    return [int(table[symbol]) for symbol in symbols]


def load_xyz_archive(path: Path) -> list[dict]:
    """Geometries from a zip of xyz files or a directory of them."""
    import zipfile

    path = Path(path)
    entries = []
    if path.is_file() and path.suffix == ".zip":
        with zipfile.ZipFile(path) as archive:
            names = sorted(name for name in archive.namelist() if name.endswith(".xyz"))
            blobs = [(name, archive.read(name).decode()) for name in names]
    else:
        blobs = [
            (str(item.relative_to(path)), item.read_text())
            for item in sorted(path.rglob("*.xyz"))
        ]
    for name, text in blobs:
        symbols, positions = _read_xyz_block(text)
        entries.append(
            {
                "label": name,
                "atomic_numbers": atomic_numbers(symbols),
                "distances": [
                    round(float(value), 8) for value in distance_fingerprint(positions)
                ],
            }
        )
    return entries


def write_development_archive(zip_path: Path, out_path: Path, sha256: str | None = None) -> dict:
    """Fingerprints of the Hermes/Sella 500 geometries gpridge was run on."""
    geometries = load_xyz_archive(zip_path)
    payload = {
        "schema": 1,
        "identity_tolerance_A": IDENTITY_TOLERANCE_A,
        "identity_rule": (
            "same composition and sorted pairwise distances differing by at most "
            "the gpridge certificate finite-difference step "
            f"({IDENTITY_TOLERANCE_A} Å)"
        ),
        "archives": [
            {
                "name": "hermes_sella_500",
                "description": (
                    "The 500 singlet and doublet geometries in the Sella SI "
                    "shipped with TheochemUI/gpr_sella_repro. The GP-dimer "
                    "campaigns in this line (mol_id, spin) are these files."
                ),
                "source": (
                    "https://github.com/TheochemUI/gpr_sella_repro "
                    "data/sella_si_data.zip"
                ),
                "sha256": sha256 or sha256_file(zip_path),
                "n_geometries": len(geometries),
                "geometries": geometries,
            }
        ],
        "named_sets_without_coordinates": {
            "baker_1996": [
                "01_hcn", "02_hcch", "03_h2co", "04_ch3o", "05_cyclopropyl",
                "06_bicyclobutane", "08_formyloxyethyl", "09_parentdielsalder",
                "10_tetrazine", "11_trans_butadiene", "12_ethane_h2_abstraction",
                "13_hf_abstraction", "14_vinyl_alcohol", "15_hocl",
                "16_h2po4_anion", "17_claisen", "18_silylene_insertion",
                "19_hnccs", "20_hconh3_cation", "21_acrolein_rot", "22_hconhoh",
                "23_hcn_h2", "24_h2cnh", "25_hcnh2",
            ],
            "birkholz": [
                "01_c2no2", "02_c5ht", "03_hcn", "04_cope", "05_cpht",
                "06_cycbut", "07_dacp2", "08_dacp_eth", "09_dfcp", "10_ene",
                "11_grignard", "12_h2co", "13_hf_eth", "14_hydro", "15_meoh",
                "16_oxirane", "17_oxycope", "18_silane", "19_sn2", "20_sulfolene",
            ],
            "note": (
                "These labels are the native boards in "
                "umaRuns/config/native_baker_paper_c555918f7.json. Their "
                "coordinates are not in this checkout (data/baker is an external "
                "archive). A directory passed as an extra geometry archive is "
                "matched with the same identity rule; absent coordinates exclude "
                "nothing and are listed here so the gap is visible."
            ),
        },
    }
    dump_json(out_path, payload)
    return payload


def load_development_archive(path: Path) -> dict:
    return json.loads(Path(path).read_text())


def _archive_buckets(archive: dict) -> dict:
    buckets: dict[tuple, list[np.ndarray]] = {}
    for source in archive.get("archives", []):
        for geometry in source["geometries"]:
            key = tuple(sorted(int(number) for number in geometry["atomic_numbers"]))
            buckets.setdefault(key, []).append(np.asarray(geometry["distances"], dtype=float))
    return buckets


def matching_development_labels(numbers, frames: dict, buckets: dict, tolerance: float) -> list[str]:
    key = tuple(sorted(int(number) for number in numbers))
    candidates = buckets.get(key)
    if not candidates:
        return []
    hits = []
    for role, frame in frames.items():
        fingerprint = distance_fingerprint(frame["positions"])
        for index, candidate in enumerate(candidates):
            if candidate.shape != fingerprint.shape:
                continue
            if float(np.max(np.abs(fingerprint - candidate))) <= tolerance:
                hits.append(f"{role}#{index}")
    return hits


def read_transition1x(path: Path) -> list[dict]:
    """Every reaction in the ``data`` group, sorted by id.

    Each id is ``formula/reaction`` (for example ``C4H8O/rxn0420``). Energies
    in the file are ωB97x/6-31G(d), in eV. Positions are Å.
    """
    import h5py

    reactions = []
    with h5py.File(path, "r") as handle:
        data = handle["data"]
        for formula in data:
            for reaction in data[formula]:
                group = data[formula][reaction]
                numbers = [int(number) for number in group["atomic_numbers"][:]]
                frames = {}
                for role in ("reactant", "transition_state", "product"):
                    subgroup = group[role]
                    frames[role] = {
                        "positions": np.asarray(subgroup["positions"][0], dtype=float).tolist(),
                        "energy_eV": float(subgroup["wB97x_6-31G(d).energy"][0]),
                        "hash": int(subgroup["hash"][()]),
                    }
                reactions.append(
                    {
                        "id": f"{formula}/{reaction}",
                        "formula": str(formula),
                        "reaction": str(reaction),
                        "atomic_numbers": numbers,
                        "frames": frames,
                    }
                )
    reactions.sort(key=lambda row: row["id"])
    return reactions


def read_catalog(path: Path) -> list[dict]:
    path = Path(path)
    if path.suffix == ".json":
        payload = json.loads(path.read_text())
        reactions = payload["reactions"] if isinstance(payload, dict) else payload
        return sorted(reactions, key=lambda row: row["id"])
    return read_transition1x(path)


def slug(reaction_id: str) -> str:
    cleaned = []
    for character in reaction_id:
        cleaned.append(character if character.isalnum() or character in "._+-" else "_")
    return "".join(cleaned)


def fraction_tag(fraction: Fraction) -> str:
    return f"{fraction.numerator}_{fraction.denominator}"


def parse_fraction(text: str) -> Fraction:
    value = Fraction(text)
    if value <= 0:
        raise ValueError(f"amplitude fraction must be positive, got {text}")
    return value


def draw_holdout(
    reactions: list[dict],
    *,
    seed: int,
    count: int,
    archive: dict | None,
    catalog_sha256: str,
) -> dict:
    """Seeded draw from reactions that are not a development geometry."""
    tolerance = IDENTITY_TOLERANCE_A
    buckets = _archive_buckets(archive) if archive else {}
    excluded = []
    eligible = []
    closest = None
    if buckets:
        for reaction in reactions:
            hits = matching_development_labels(
                reaction["atomic_numbers"], reaction["frames"], buckets, tolerance
            )
            if hits:
                excluded.append({"id": reaction["id"], "matches": hits})
            else:
                eligible.append(reaction)
    else:
        eligible = list(reactions)
    # Record the nearest development geometry even when nothing is excluded,
    # so an empty exclusion is a measured result.
    if buckets:
        nearest = _nearest_development(reactions, buckets)
        closest = nearest
    exclusion_blob = {
        "tolerance_A": tolerance,
        "excluded_ids": [row["id"] for row in excluded],
        "archive_names": [item["name"] for item in (archive or {}).get("archives", [])],
        "named_sets_without_coordinates": (archive or {}).get(
            "named_sets_without_coordinates", {}
        ),
    }
    exclusion_sha = hashlib.sha256(
        json.dumps(exclusion_blob, sort_keys=True).encode()
    ).hexdigest()
    rng = rng_for(seed, "t1x-reaction-draw", catalog_sha256, exclusion_sha, count)
    chosen = sample_without_replacement(
        [reaction["id"] for reaction in eligible], count, rng
    )
    by_id = {reaction["id"]: reaction for reaction in eligible}
    return {
        "schema": 1,
        "status": "ready",
        "seed": int(seed),
        "n_requested": int(count),
        "catalog_sha256": catalog_sha256,
        "exclusion_sha256": exclusion_sha,
        "pool": len(reactions),
        "eligible": len(eligible),
        "excluded": excluded,
        "n_excluded": len(excluded),
        "nearest_development_geometry": closest,
        "identity_tolerance_A": tolerance,
        "named_sets_without_coordinates": exclusion_blob["named_sets_without_coordinates"],
        "algorithm": (
            "SHA-256 mixed seed into random.Random (MT19937); "
            "sample_without_replacement via randrange on ids sorted lexicographically "
            "after dropping geometric identity matches"
        ),
        "reaction_ids": chosen,
        "reactions": [by_id[reaction_id] for reaction_id in chosen],
    }


def _nearest_development(reactions: list[dict], buckets: dict) -> dict | None:
    best = None
    for reaction in reactions:
        key = tuple(sorted(int(number) for number in reaction["atomic_numbers"]))
        candidates = buckets.get(key)
        if not candidates:
            continue
        for role, frame in reaction["frames"].items():
            fingerprint = distance_fingerprint(frame["positions"])
            for candidate in candidates:
                if candidate.shape != fingerprint.shape:
                    continue
                delta = float(np.max(np.abs(fingerprint - candidate)))
                if best is None or delta < best["chebyshev_A"]:
                    best = {
                        "id": reaction["id"],
                        "role": role,
                        "chebyshev_A": delta,
                    }
    return best


def displacement_plan(seed: int, reaction: dict, fractions: list[Fraction], replicates: int) -> list[dict]:
    """One record per (fraction, replicate). Coordinates are filled at search time."""
    bond = median_nearest_neighbour(reaction["frames"]["transition_state"]["positions"])
    plan = []
    for fraction in fractions:
        for replicate in range(replicates):
            plan.append(
                {
                    "reaction_id": reaction["id"],
                    "slug": slug(reaction["id"]),
                    "amplitude_fraction": str(fraction),
                    "amplitude_tag": fraction_tag(fraction),
                    "replicate": replicate,
                    "dft_median_nearest_neighbour_A": bond,
                    "dft_target_rmsd_A": float(fraction) * bond,
                    "seed_parts": [
                        seed,
                        reaction["id"],
                        str(fraction),
                        replicate,
                        "displacement",
                    ],
                }
            )
    return plan


def apply_displacement(positions, seed_parts: list, target_rmsd: float) -> np.ndarray:
    return displace(positions, rng_for(*seed_parts), target_rmsd)


def summarise(records: list[dict], fractions: list[str]) -> dict:
    """Return rate against amplitude. Rates are null when nothing was searched."""
    rows = []
    for fraction in fractions:
        subset = [
            record
            for record in records
            if record.get("amplitude_fraction") == fraction
            and record.get("outcome") not in (None, "blocked", "skipped")
        ]
        counts: dict[str, int] = {}
        for record in subset:
            counts[record["outcome"]] = counts.get(record["outcome"], 0) + 1
        same = counts.get("same_saddle", 0)
        rows.append(
            {
                "amplitude_fraction": fraction,
                "n_executed": len(subset),
                "same_saddle": same,
                "different_saddle": counts.get("different_saddle", 0),
                "certificate_fail": counts.get("certificate_fail", 0),
                "failed": counts.get("failed", 0),
                "return_rate": (same / len(subset)) if subset else None,
            }
        )
    blocked = [record for record in records if record.get("outcome") == "blocked"]
    return {
        "schema": 1,
        "by_amplitude": rows,
        "n_records": len(records),
        "n_blocked": len(blocked),
        "blocked_reasons": sorted({record.get("reason", "") for record in blocked}),
    }


def _serialise() -> None:
    for name in SERIAL_ENV:
        os.environ[name] = "1"
    # Torch's intra-op pool ignores the BLAS variables. One thread is the
    # campaign rule, including when the oracle is a torch model.
    try:
        import torch
    except ImportError:
        return
    torch.set_num_threads(1)
    try:
        torch.set_num_interop_threads(1)
    except RuntimeError:
        pass


def _git(dest: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["git", *args], cwd=dest, text=True, capture_output=True
    )


def _resolve_revision(dest: Path, revision: str) -> str | None:
    """Full commit id if ``revision`` is already in ``dest``, else None."""
    probe = _git(dest, "rev-parse", "--verify", "--quiet", f"{revision}^{{commit}}")
    if probe.returncode != 0:
        return None
    resolved = probe.stdout.strip()
    return resolved or None


def probe_source(repo: str, revision: str, dest: Path) -> dict:
    """Fetch ``revision`` of gpridge. A failed fetch is the whole record.

    A checkout that already contains the commit is used as it stands. Fetching
    it again fails for a local build whose origin is unreachable, and a
    detached checkout would move a tree the caller already built.
    """
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    record = {
        "schema": 1,
        "repo": repo,
        "revision_requested": revision,
        "dest": str(dest),
    }
    present = (
        dest.exists()
        and (dest / ".git").exists()
        and _resolve_revision(dest, revision) is not None
    )
    if present:
        resolved = _resolve_revision(dest, revision)
        head = _git(dest, "rev-parse", "HEAD")
        record["git_returncode"] = 0
        record["git_stderr"] = ""
        record["git_stdout"] = "revision already present; fetch skipped"
        if head.returncode != 0:
            record["status"] = "blocked"
            record["reason"] = "gpridge checkout failed"
            record["git_returncode"] = head.returncode
            record["git_stderr"] = _scrub(head.stderr)
            return record
        if head.stdout.strip() == resolved:
            record["checkout_returncode"] = 0
            record["checkout_stderr"] = (
                "HEAD already at the requested revision; checkout skipped"
            )
            record["revision"] = head.stdout.strip()
        else:
            checkout = _git(dest, "checkout", "--detach", resolved)
            record["checkout_returncode"] = checkout.returncode
            record["checkout_stderr"] = _scrub(checkout.stderr)
            if checkout.returncode != 0:
                record["status"] = "blocked"
                record["reason"] = "gpridge revision is not in the checkout"
                return record
            head = _git(dest, "rev-parse", "HEAD")
            record["revision"] = head.stdout.strip()
    else:
        if dest.exists() and (dest / ".git").exists():
            fetch = subprocess.run(
                ["git", "fetch", "--depth", "1", "origin", revision],
                cwd=dest,
                text=True,
                capture_output=True,
            )
        else:
            if dest.exists():
                shutil.rmtree(dest)
            fetch = subprocess.run(
                [
                    "git",
                    "clone",
                    "--filter=blob:none",
                    "--depth",
                    "1",
                    repo,
                    str(dest),
                ],
                text=True,
                capture_output=True,
            )
            if fetch.returncode == 0:
                fetch = subprocess.run(
                    ["git", "fetch", "--depth", "1", "origin", revision],
                    cwd=dest,
                    text=True,
                    capture_output=True,
                )
        record["git_returncode"] = fetch.returncode
        record["git_stderr"] = _scrub(fetch.stderr)
        record["git_stdout"] = _scrub(fetch.stdout)
        if fetch.returncode != 0:
            record["status"] = "blocked"
            record["reason"] = "gpridge checkout failed"
            return record
        checkout = subprocess.run(
            ["git", "checkout", "--detach", revision],
            cwd=dest,
            text=True,
            capture_output=True,
        )
        record["checkout_returncode"] = checkout.returncode
        record["checkout_stderr"] = _scrub(checkout.stderr)
        if checkout.returncode != 0:
            record["status"] = "blocked"
            record["reason"] = "gpridge revision is not in the checkout"
            return record
        head = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=dest,
            text=True,
            capture_output=True,
            check=True,
        )
        record["revision"] = head.stdout.strip()
    import_error = _try_import_gpridge(dest)
    record["import_error"] = import_error
    if import_error:
        record["status"] = "blocked"
        record["reason"] = "gpridge is checked out but gpr_optim does not import"
        return record
    if not record["revision"].startswith(revision) and record["revision"] != revision:
        record["status"] = "blocked"
        record["reason"] = "checked out revision does not match the requested commit"
        return record
    record["status"] = "ready"
    record["reason"] = ""
    return record


def _scrub(text: str | None) -> str:
    if not text:
        return ""
    redacted = []
    for line in text.splitlines():
        if "://" in line and "@" in line:
            redacted.append("[redacted credential url]")
        else:
            redacted.append(line)
    return "\n".join(redacted)


_IMPORT_PROBE = """
import pathlib
import sys

dest = pathlib.Path(sys.argv[1]).resolve()
import gpr_optim
from gpr_optim.dimer import GPDimer
from gpr_optim.gp import GaussianProcess

path = pathlib.Path(gpr_optim.__file__).resolve()
if dest != path and dest not in path.parents:
    raise SystemExit(f"gpr_optim loaded from {path}, outside {dest}")
print(getattr(gpr_optim, "__version__", ""))
print(path)
"""


def _try_import_gpridge(dest: Path) -> str | None:
    """Import this checkout's dimer.

    ``PYTHONPATH`` finds a tree that already contains the extension. An
    editable build keeps the extension in the build directory and exposes it
    through the interpreter, so that attempt is second. Either way the loaded
    package has to be this checkout, not some other install.
    """
    dest = Path(dest)
    attempts = []
    forced = os.environ.copy()
    forced["PYTHONPATH"] = str(dest / "python") + (
        os.pathsep + forced["PYTHONPATH"] if forced.get("PYTHONPATH") else ""
    )
    attempts.append(forced)
    attempts.append(os.environ.copy())
    errors = []
    for env in attempts:
        probe = subprocess.run(
            [sys.executable, "-c", _IMPORT_PROBE, str(dest)],
            cwd=dest,
            text=True,
            capture_output=True,
            env=env,
        )
        if probe.returncode == 0:
            return None
        errors.append((probe.stderr or probe.stdout or "import failed").strip())
    return errors[-1]


def probe_engine(model: str, task: str) -> dict:
    """The oracle the other gpridge campaigns use, or a record of why not.

    ``public_gp_runtime.uma_oracle`` builds a fairchem ``FAIRChemCalculator``
    around ``pretrained_mlip.get_predict_unit(model)`` with ``task_name``.
    That is the engine. This probe does not substitute a different potential.
    """
    record = {
        "schema": 1,
        "requested": "uma",
        "model": model,
        "task": task,
        "attempts": [],
        "dft_reference": (
            "Transition1x transition states are ωB97x/6-31G(d). "
            "They are re-optimised on the engine before they are used as targets."
        ),
    }
    try:
        import fairchem
        from fairchem.core import FAIRChemCalculator, pretrained_mlip
    except Exception as exc:  # noqa: BLE001 - the failure is the probe result
        record["attempts"].append(
            {"name": "fairchem", "status": "missing", "error": f"{type(exc).__name__}: {exc}"}
        )
        record["status"] = "blocked"
        record["selected"] = None
        record["reason"] = (
            "UMA via fairchem is the energy/force engine the gpridge campaigns "
            "use (FAIRChemCalculator, pretrained uma model, task omol). "
            "fairchem is not importable in this interpreter, and no other "
            "engine was substituted."
        )
        return record
    record["attempts"].append(
        {"name": "fairchem", "status": "imported", "version": getattr(fairchem, "__version__", None)}
    )
    try:
        import torch

        device = "cuda" if torch.cuda.is_available() else "cpu"
        unit = pretrained_mlip.get_predict_unit(model, device=device)
        calculator = FAIRChemCalculator(unit, task_name=task)
    except Exception as exc:  # noqa: BLE001
        record["attempts"].append(
            {"name": "uma-construct", "status": "failed", "error": f"{type(exc).__name__}: {exc}"}
        )
        record["status"] = "blocked"
        record["selected"] = None
        record["reason"] = "fairchem imports but the UMA calculator could not be constructed"
        return record
    record["attempts"].append({"name": "uma-construct", "status": "ok", "device": device})
    record["status"] = "ready"
    record["selected"] = "uma"
    record["reason"] = ""
    record["calculator_type"] = type(calculator).__name__
    return record


def make_calculator(engine: dict):
    """Build the calculator described by a ready engine record."""
    if engine.get("selected") != "uma":
        raise RuntimeError(engine.get("reason") or "no engine")
    import torch
    from fairchem.core import FAIRChemCalculator, pretrained_mlip

    device = "cuda" if torch.cuda.is_available() else "cpu"
    unit = pretrained_mlip.get_predict_unit(engine["model"], device=device)
    return FAIRChemCalculator(unit, task_name=engine["task"])


def counting_calculator(inner):
    """ASE calculator that counts ``calculate`` calls of ``inner``."""
    from ase.calculators.calculator import Calculator, all_changes

    class CountingCalculator(Calculator):
        implemented_properties = ["energy", "forces"]

        def __init__(self):
            super().__init__()
            self.inner = inner
            self.calls = 0

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            self.calls += 1
            self.inner.calculate(atoms, properties, system_changes)
            self.results = dict(self.inner.results)

    return CountingCalculator()


def run_dimer(atoms, calculator, *, seed: int, force_tolerance: float) -> dict:
    """gpridge single-ended dimer, default settings, one linalg thread.

    ``GPDimer.run(fmax=...)`` loads ``default_parameters``, replaces the dimer
    keys with ``canonical_dimer_parameters`` (what ``gprd`` runs with), and
    sets the force tolerance. No other parameter is overridden. The step
    budget stays the driver's default.
    """
    _serialise()
    import gpr_optim
    from gpr_optim.dimer import GPDimer
    from gpr_optim.gp import GaussianProcess

    gpr_optim.set_linalg_threads(1)
    counter = counting_calculator(calculator)
    started = time.perf_counter()
    dimer = GPDimer(atoms, oracle=counter, gp=GaussianProcess(), seed=int(seed))
    try:
        converged = bool(dimer.run(fmax=float(force_tolerance)))
        error = None
    except Exception as exc:  # noqa: BLE001 - a search failure is a result
        converged = False
        error = f"{type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - started
    return {
        "converged": converged,
        "error": error,
        "search_calls": int(getattr(dimer, "oracle_calls", counter.calls) or 0),
        "search_calls_wrapper": int(counter.calls),
        "search_wall_s": elapsed,
        "termination_reason": getattr(dimer, "termination_reason", None),
        "atoms": dimer.atoms,
        "counter": counter,
        "gpridge_version": getattr(gpr_optim, "__version__", None),
    }


def run_certificate(atoms, gpridge_root: Path) -> dict:
    """gpridge's ``validate_saddle.analyze_saddle`` on ``atoms.calc``."""
    scripts = Path(gpridge_root) / "scripts"
    sys.path.insert(0, str(scripts))
    from validate_saddle import analyze_saddle

    counter = atoms.calc
    before = int(getattr(counter, "calls", 0))
    started = time.perf_counter()
    try:
        report = analyze_saddle(atoms, displacement=IDENTITY_TOLERANCE_A, frequency_tolerance=50.0)
        error = None
    except Exception as exc:  # noqa: BLE001
        report = None
        error = f"{type(exc).__name__}: {exc}"
    elapsed = time.perf_counter() - started
    after = int(getattr(counter, "calls", before))
    passed = bool(report and report.get("is_first_order_saddle"))
    return {
        "pass": passed if report is not None else None,
        "error": error,
        "calls": after - before,
        "wall_s": elapsed,
        "report": report,
    }


def atoms_from_frame(numbers, positions):
    from ase import Atoms

    return Atoms(numbers=list(numbers), positions=np.asarray(positions, dtype=float))


def reoptimise_reference(reaction: dict, calculator, gpridge_root: Path, *, seed: int, force_tolerance: float) -> dict:
    """Relax the DFT transition state on the engine and certify it."""
    frame = reaction["frames"]["transition_state"]
    atoms = atoms_from_frame(reaction["atomic_numbers"], frame["positions"])
    search = run_dimer(atoms, calculator, seed=seed, force_tolerance=force_tolerance)
    record = {
        "reaction_id": reaction["id"],
        "dft_energy_eV": frame["energy_eV"],
        "dft_hash": frame["hash"],
        "dft_note": "Transition1x energy is ωB97x/6-31G(d), not the engine energy",
        "converged": search["converged"],
        "search_calls": search["search_calls"],
        "search_calls_wrapper": search["search_calls_wrapper"],
        "search_wall_s": search["search_wall_s"],
        "termination_reason": search["termination_reason"],
        "error": search["error"],
        "gpridge_version": search["gpridge_version"],
    }
    if not search["converged"]:
        record["status"] = "failed"
        record["certificate"] = {"pass": None, "calls": 0, "wall_s": 0.0}
        return record
    search["atoms"].calc = search["counter"]
    certificate = run_certificate(search["atoms"], gpridge_root)
    record["certificate"] = {
        "pass": certificate["pass"],
        "calls": certificate["calls"],
        "wall_s": certificate["wall_s"],
        "error": certificate["error"],
        "max_force_eV_per_A": None
        if not certificate["report"]
        else certificate["report"].get("max_force_eV_per_A"),
        "n_imaginary": None
        if not certificate["report"]
        else certificate["report"].get("n_imaginary"),
        "index": None if not certificate["report"] else certificate["report"].get("index"),
        "vibrational_frequencies_cm_inv": None
        if not certificate["report"]
        else certificate["report"].get("vibrational_frequencies_cm_inv"),
        "energy_eV": None if not certificate["report"] else certificate["report"].get("energy_eV"),
    }
    positions = search["atoms"].get_positions()
    record["positions"] = positions.tolist()
    record["median_nearest_neighbour_A"] = median_nearest_neighbour(positions)
    if certificate["pass"] and certificate["report"] is not None:
        record["thresholds"] = harmonic_thresholds(
            certificate["report"]["vibrational_frequencies_cm_inv"],
            search["atoms"].get_masses(),
            force_tolerance,
        )
        record["status"] = "certified" if record["thresholds"]["defined"] else "undefined_curvature"
    else:
        record["thresholds"] = None
        record["status"] = "not_first_order"
    return record


def run_displacement(
    reaction: dict,
    reference: dict,
    plan: dict,
    calculator,
    gpridge_root: Path,
    *,
    seed: int,
    force_tolerance: float,
) -> dict:
    """Displace the re-optimised saddle and search from that geometry."""
    record = {
        "reaction_id": reaction["id"],
        "seed": int(seed),
        "amplitude_fraction": plan["amplitude_fraction"],
        "replicate": plan["replicate"],
        "force_tolerance_eV_per_A": force_tolerance,
        "threads": 1,
    }
    if reference.get("status") != "certified":
        record["outcome"] = "skipped"
        record["reason"] = f"reference status {reference.get('status')}"
        return record
    bond = reference["median_nearest_neighbour_A"]
    fraction = Fraction(plan["amplitude_fraction"])
    target = float(fraction) * bond
    seed_parts = [seed, reaction["id"], str(fraction), plan["replicate"], "displacement"]
    kicked = apply_displacement(reference["positions"], seed_parts, target)
    record["target_rmsd_A"] = target
    record["median_nearest_neighbour_A"] = bond
    record["applied_rmsd_A"] = aligned_rmsd(kicked, reference["positions"])
    atoms = atoms_from_frame(reaction["atomic_numbers"], kicked)
    search_seed = mix_seed(seed, reaction["id"], str(fraction), plan["replicate"], "dimer-orient")
    search = run_dimer(atoms, calculator, seed=search_seed, force_tolerance=force_tolerance)
    record.update(
        {
            "converged": search["converged"],
            "search_calls": search["search_calls"],
            "search_calls_wrapper": search["search_calls_wrapper"],
            "search_wall_s": search["search_wall_s"],
            "termination_reason": search["termination_reason"],
            "error": search["error"],
            "gpridge_version": search["gpridge_version"],
        }
    )
    if not search["converged"]:
        record["certificate_pass"] = None
        record["certificate_calls"] = 0
        record["certificate_wall_s"] = 0.0
        record["outcome"] = "failed"
        record["wall_s"] = search["search_wall_s"]
        return record
    search["atoms"].calc = search["counter"]
    certificate = run_certificate(search["atoms"], gpridge_root)
    thresholds = reference["thresholds"]
    positions = search["atoms"].get_positions()
    rmsd = aligned_rmsd(positions, reference["positions"])
    energy = None if not certificate["report"] else certificate["report"].get("energy_eV")
    reference_energy = reference["certificate"]["energy_eV"]
    delta = None if energy is None or reference_energy is None else energy - reference_energy
    record.update(
        {
            "certificate_pass": certificate["pass"],
            "certificate_calls": certificate["calls"],
            "certificate_wall_s": certificate["wall_s"],
            "certificate_error": certificate["error"],
            "certificate_index": None if not certificate["report"] else certificate["report"].get("index"),
            "aligned_rmsd_A": rmsd,
            "energy_difference_eV": delta,
            "rmsd_threshold_A": thresholds["rmsd_threshold_A"],
            "energy_threshold_eV": thresholds["energy_threshold_eV"],
            "wall_s": search["search_wall_s"] + certificate["wall_s"],
        }
    )
    record["outcome"] = classify_outcome(
        converged=True,
        certificate_pass=certificate["pass"],
        rmsd=rmsd,
        energy_difference=delta,
        rmsd_threshold=thresholds["rmsd_threshold_A"],
        energy_threshold=thresholds["energy_threshold_eV"],
    )
    return record


def download_transition1x(dest: Path, url: str = TRANSITION1X_URL) -> None:
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    temporary = dest.with_suffix(dest.suffix + ".partial")
    subprocess.run(
        ["curl", "-L", "--fail", "--retry", "5", "--retry-all-errors", "-o", str(temporary), url],
        check=True,
    )
    digest = sha256_file(temporary)
    if digest != TRANSITION1X_SHA256:
        temporary.unlink(missing_ok=True)
        raise RuntimeError(
            f"Transition1x sha256 {digest} does not match {TRANSITION1X_SHA256}"
        )
    temporary.replace(dest)


def ensure_dataset(path: Path, url: str = TRANSITION1X_URL) -> str:
    path = Path(path)
    if not path.is_file():
        download_transition1x(path, url)
    digest = sha256_file(path)
    if digest != TRANSITION1X_SHA256:
        raise RuntimeError(f"Transition1x sha256 {digest} does not match {TRANSITION1X_SHA256}")
    return digest


def _cmd_draw(args) -> int:
    dataset = Path(args.dataset)
    if args.download:
        digest = ensure_dataset(dataset, args.url)
    else:
        digest = sha256_file(dataset) if dataset.is_file() else ""
        if args.require_sha and digest != TRANSITION1X_SHA256:
            raise SystemExit(f"dataset sha256 {digest} != {TRANSITION1X_SHA256}")
    reactions = read_catalog(dataset)
    archive = load_development_archive(args.archive) if args.archive else None
    if args.extra_geometry:
        extra = load_xyz_archive(args.extra_geometry)
        archive = archive or {"archives": [], "named_sets_without_coordinates": {}}
        archive.setdefault("archives", []).append(
            {
                "name": "extra",
                "sha256": sha256_file(args.extra_geometry) if Path(args.extra_geometry).is_file() else None,
                "n_geometries": len(extra),
                "geometries": extra,
            }
        )
    fractions = [parse_fraction(item) for item in args.fractions]
    draw = draw_holdout(
        reactions,
        seed=args.seed,
        count=args.n,
        archive=archive,
        catalog_sha256=digest or hashlib.sha256(
            json.dumps([row["id"] for row in reactions]).encode()
        ).hexdigest(),
    )
    for reaction in draw["reactions"]:
        reaction["displacements"] = displacement_plan(args.seed, reaction, fractions, args.k)
    draw["k"] = args.k
    draw["amplitude_fractions"] = [str(item) for item in fractions]
    draw["gpridge_revision"] = args.revision
    dump_json(args.out, draw)
    print(
        f"seed={args.seed} pool={draw['pool']} excluded={draw['n_excluded']} "
        f"ids={','.join(draw['reaction_ids'])}",
        flush=True,
    )
    return 0


def _cmd_source(args) -> int:
    record = probe_source(args.repo, args.revision, Path(args.dest))
    dump_json(args.out, record)
    print(record["status"], record.get("reason", ""), flush=True)
    return 0


def _cmd_engine(args) -> int:
    record = probe_engine(args.model, args.task)
    dump_json(args.out, record)
    print(record["status"], record.get("reason", ""), flush=True)
    return 0


def _load_draw_reaction(draw: dict, reaction_id: str | None, slug_value: str | None) -> dict:
    if reaction_id:
        for reaction in draw["reactions"]:
            if reaction["id"] == reaction_id:
                return reaction
        raise SystemExit(f"{reaction_id} is not in this draw")
    for reaction in draw["reactions"]:
        if reaction["displacements"][0]["slug"] == slug_value:
            return reaction
    raise SystemExit(f"slug {slug_value} is not in this draw")


def _parse_fraction_token(text: str) -> str:
    """Accept ``1/16`` or the filename tag ``1_16`` and return ``1/16``."""
    token = text.replace("_", "/") if "_" in text and "/" not in text else text
    return str(parse_fraction(token))


def _cmd_reference(args) -> int:
    draw = json.loads(Path(args.draw).read_text())
    source = json.loads(Path(args.source).read_text())
    engine = json.loads(Path(args.engine).read_text())
    reaction = _load_draw_reaction(draw, args.reaction, args.slug)
    if source.get("status") != "ready" or engine.get("status") != "ready":
        reason = source.get("reason") or engine.get("reason") or "source or engine is not ready"
        dump_json(
            args.out,
            {
                "reaction_id": reaction["id"],
                "status": "blocked",
                "reason": reason,
                "source_status": source.get("status"),
                "engine_status": engine.get("status"),
            },
        )
        return 0
    _serialise()
    root = Path(source["dest"])
    sys.path.insert(0, str(root / "python"))
    calculator = make_calculator(engine)
    record = reoptimise_reference(
        reaction,
        calculator,
        root,
        seed=mix_seed(draw["seed"], reaction["id"], "reference"),
        force_tolerance=args.fmax,
    )
    record["gpridge_revision"] = source.get("revision")
    record["engine"] = engine.get("selected")
    dump_json(args.out, record)
    print(reaction["id"], record["status"], flush=True)
    return 0


def _cmd_search(args) -> int:
    draw = json.loads(Path(args.draw).read_text())
    source = json.loads(Path(args.source).read_text())
    engine = json.loads(Path(args.engine).read_text())
    reference = json.loads(Path(args.reference).read_text())
    reaction = _load_draw_reaction(draw, args.reaction, args.slug)
    fraction = _parse_fraction_token(args.fraction)
    plan = next(
        item
        for item in reaction["displacements"]
        if item["amplitude_fraction"] == fraction and item["replicate"] == args.replicate
    )
    if source.get("status") != "ready" or engine.get("status") != "ready":
        dump_json(
            args.out,
            {
                "reaction_id": reaction["id"],
                "amplitude_fraction": fraction,
                "replicate": args.replicate,
                "outcome": "blocked",
                "reason": source.get("reason") or engine.get("reason"),
                "search_calls": None,
                "certificate_calls": None,
                "wall_s": None,
            },
        )
        return 0
    if reference.get("status") == "blocked":
        dump_json(
            args.out,
            {
                "reaction_id": reaction["id"],
                "amplitude_fraction": fraction,
                "replicate": args.replicate,
                "outcome": "blocked",
                "reason": reference.get("reason"),
                "search_calls": None,
                "certificate_calls": None,
                "wall_s": None,
            },
        )
        return 0
    _serialise()
    root = Path(source["dest"])
    sys.path.insert(0, str(root / "python"))
    calculator = make_calculator(engine)
    record = run_displacement(
        reaction,
        reference,
        plan,
        calculator,
        root,
        seed=draw["seed"],
        force_tolerance=args.fmax,
    )
    record["gpridge_revision"] = source.get("revision")
    record["engine"] = engine.get("selected")
    dump_json(args.out, record)
    print(reaction["id"], fraction, args.replicate, record["outcome"], flush=True)
    return 0


def _cmd_summary(args) -> int:
    draw = json.loads(Path(args.draw).read_text())
    records = [json.loads(Path(path).read_text()) for path in args.cells]
    summary = summarise(records, draw["amplitude_fractions"])
    summary["seed"] = draw["seed"]
    summary["reaction_ids"] = draw["reaction_ids"]
    summary["n_excluded"] = draw["n_excluded"]
    summary["pool"] = draw["pool"]
    summary["eligible"] = draw["eligible"]
    summary["nearest_development_geometry"] = draw["nearest_development_geometry"]
    summary["catalog_sha256"] = draw["catalog_sha256"]
    summary["gpridge_revision"] = draw.get("gpridge_revision")
    source = json.loads(Path(args.source).read_text()) if args.source else {}
    engine = json.loads(Path(args.engine).read_text()) if args.engine else {}
    summary["source_status"] = source.get("status")
    summary["engine_status"] = engine.get("status")
    executed = sum(row["n_executed"] for row in summary["by_amplitude"])
    if executed == 0:
        summary["status"] = "blocked"
        summary["reason"] = (
            source.get("reason")
            or engine.get("reason")
            or (records[0].get("reason") if records else "")
            or "no searches were executed"
        )
    else:
        summary["status"] = "complete"
        summary["reason"] = ""
    dump_json(args.out, summary)
    for row in summary["by_amplitude"]:
        rate = "NA" if row["return_rate"] is None else f"{row['return_rate']:.4f}"
        print(
            f"{row['amplitude_fraction']}\t{row['n_executed']}\t{row['same_saddle']}\t{rate}",
            flush=True,
        )
    return 0


def _cmd_table(args) -> int:
    summaries = [json.loads(Path(path).read_text()) for path in args.summaries]
    fractions = summaries[0]["by_amplitude"] if summaries else []
    keys = [row["amplitude_fraction"] for row in fractions]
    rows = []
    for fraction in keys:
        executed = same = 0
        blocked = True
        for summary in summaries:
            match = next(row for row in summary["by_amplitude"] if row["amplitude_fraction"] == fraction)
            executed += match["n_executed"]
            same += match["same_saddle"]
            blocked = blocked and summary.get("status") == "blocked" and match["n_executed"] == 0
        rows.append(
            {
                "amplitude_fraction": fraction,
                "n_executed": executed,
                "same_saddle": same,
                "return_rate": (same / executed) if executed else None,
            }
        )
    payload = {
        "schema": 1,
        "seeds": [summary["seed"] for summary in summaries],
        "gpridge_revision": summaries[0].get("gpridge_revision") if summaries else None,
        "by_amplitude": rows,
        "per_seed": [
            {
                "seed": summary["seed"],
                "status": summary.get("status"),
                "reason": summary.get("reason"),
                "reaction_ids": summary.get("reaction_ids"),
                "pool": summary.get("pool"),
                "n_excluded": summary.get("n_excluded"),
                "by_amplitude": summary["by_amplitude"],
            }
            for summary in summaries
        ],
    }
    dump_json(args.out, payload)
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)

    fetch = sub.add_parser("fetch")
    fetch.add_argument("--dataset", type=Path, required=True)
    fetch.add_argument("--url", default=TRANSITION1X_URL)

    development = sub.add_parser("development-archive")
    development.add_argument("--zip", type=Path, required=True)
    development.add_argument("--out", type=Path, required=True)
    development.add_argument("--sha256")

    draw = sub.add_parser("draw")
    draw.add_argument("--dataset", type=Path, required=True)
    draw.add_argument("--archive", type=Path)
    draw.add_argument("--extra-geometry", type=Path)
    draw.add_argument("--seed", type=int, required=True)
    draw.add_argument("--n", type=int, required=True)
    draw.add_argument("--k", type=int, required=True)
    draw.add_argument("--fractions", nargs="+", required=True)
    draw.add_argument("--revision", default=GPRIDGE_REVISION)
    draw.add_argument("--url", default=TRANSITION1X_URL)
    draw.add_argument("--download", action="store_true")
    draw.add_argument("--require-sha", action="store_true")
    draw.add_argument("--out", type=Path, required=True)

    source = sub.add_parser("source")
    source.add_argument("--repo", default=GPRIDGE_REPO)
    source.add_argument("--revision", default=GPRIDGE_REVISION)
    source.add_argument("--dest", type=Path, required=True)
    source.add_argument("--out", type=Path, required=True)

    engine = sub.add_parser("engine")
    engine.add_argument("--model", default="uma-s-1p1")
    engine.add_argument("--task", default="omol")
    engine.add_argument("--out", type=Path, required=True)

    reference = sub.add_parser("reference")
    reference.add_argument("--draw", type=Path, required=True)
    reference.add_argument("--source", type=Path, required=True)
    reference.add_argument("--engine", type=Path, required=True)
    reference.add_argument("--reaction")
    reference.add_argument("--slug")
    reference.add_argument("--fmax", type=float, default=FORCE_TOLERANCE_EV_PER_A)
    reference.add_argument("--out", type=Path, required=True)

    search = sub.add_parser("search")
    search.add_argument("--draw", type=Path, required=True)
    search.add_argument("--source", type=Path, required=True)
    search.add_argument("--engine", type=Path, required=True)
    search.add_argument("--reference", type=Path, required=True)
    search.add_argument("--reaction")
    search.add_argument("--slug")
    search.add_argument("--fraction", required=True)
    search.add_argument("--replicate", type=int, required=True)
    search.add_argument("--fmax", type=float, default=FORCE_TOLERANCE_EV_PER_A)
    search.add_argument("--out", type=Path, required=True)

    summary = sub.add_parser("summary")
    summary.add_argument("--draw", type=Path, required=True)
    summary.add_argument("--source", type=Path)
    summary.add_argument("--engine", type=Path)
    summary.add_argument("--cells", nargs="*", default=[])
    summary.add_argument("--out", type=Path, required=True)

    table = sub.add_parser("table")
    table.add_argument("--summaries", nargs="+", required=True)
    table.add_argument("--out", type=Path, required=True)
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "development-archive":
        write_development_archive(args.zip, args.out, args.sha256)
        return 0
    if args.command == "fetch":
        digest = ensure_dataset(args.dataset, args.url)
        print(digest, flush=True)
        return 0
    commands = {
        "draw": _cmd_draw,
        "source": _cmd_source,
        "engine": _cmd_engine,
        "reference": _cmd_reference,
        "search": _cmd_search,
        "summary": _cmd_summary,
        "table": _cmd_table,
    }
    return commands[args.command](args)


if __name__ == "__main__":
    raise SystemExit(main())
