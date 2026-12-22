"""The Lennard-Jones kernels give the same bits on any host.

``surfaces.lennard_jones`` and ``ase_lj.LennardJones`` take their powers
from the vendored SVML power routine instead of ``np.power``, which
NumPy dispatches by CPU. The pair loops and the GMIN kernel are plain
IEEE operations built for the x86-64-v2 baseline with no FMA
contraction. The digests are each kernel's energy and gradient on every
committed LJ38 start, and the energy, forces and stress of the periodic
crystals below, so a host or a CPU path that changes a bit fails here.
"""

from __future__ import annotations

import functools
import hashlib
import itertools
import json
import math
import os
import subprocess
import sys
import tarfile
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from benchmarks.bench_eon_develop import _lj_cut_python, lj_cut
from optbench import ase_lj, fastpot, gmin_pot, lj, pes, potentials, surfaces
from optbench.campaign import geometry_archive

ROOT = Path(__file__).resolve().parents[1]
CON_ARCHIVES = (
    "website/tsopt/LJ38/coords-con.tar.gz",
    "website/lowest-eigenvector/lj38/coords-con.tar.gz",
    "website/minimization/lj38/lj38-clusters.tgz",
)
XYZ_ARCHIVES = (
    "website/double-ended-saddle-search/lj38/coords.tgz",
    "website/double-ended-saddle-search/lj38_2ts_separation/coords.tgz",
)
STARTS = 1602


SMOOTH = {"rc": 3.0, "smooth": True}


def _ase(calculator, positions: np.ndarray, **cutoff) -> tuple[float, np.ndarray]:
    from ase import Atoms

    atoms = Atoms(symbols=["Ar"] * len(positions), positions=positions, pbc=False)
    atoms.calc = calculator(epsilon=1.0, sigma=1.0, **(cutoff or {"rc": 40.0}))
    return atoms.get_potential_energy(), atoms.get_forces()


KERNELS = {
    "surfaces.lennard_jones": lambda pos: surfaces.lennard_jones(pos),
    "potentials.lennard_jones": lambda pos: potentials.lennard_jones(pos),
    "pes.lennard_jones": lambda pos: pes.lennard_jones(pos),
    "lj.lj_cluster": lambda pos: lj.lj_cluster(pos.ravel().tolist()),
    "lj_cut": lambda pos: lj_cut(pos.ravel().tolist(), epsilon=1.0, sigma=1.0, cutoff=40.0),
    "gmin_pot.lennard_jones_compiled": lambda pos: gmin_pot.lennard_jones_compiled(pos),
    "ase_lj.LennardJones": lambda pos: _ase(ase_lj.LennardJones, pos),
    "ase_lj.LennardJones smooth": lambda pos: _ase(ase_lj.LennardJones, pos, **SMOOTH),
}
DIGESTS = {
    "surfaces.lennard_jones": "6cd5812079be60f4918f3a59c59fea0d7129cee15d22033a3e4b184f373840bc",
    "potentials.lennard_jones": "efaa319caaafbfc6dad0609d39f1b3c9209598be073c715451428573c3302013",
    "pes.lennard_jones": "296d44a0e93ae54ea7cc6b2c2c77315285e934c0947969bc711e55c85359d3d9",
    "lj.lj_cluster": "9cee6a3369f8b989f2bf9860f2245bb4001860d6b8c31890fa582d8802ac86cf",
    "lj_cut": "2b612182fff31f3ad18f7253930580cd3679e1fa78416618c8a002695a6584ce",
    "gmin_pot.lennard_jones_compiled": "418d146ecfe93531de15acc7ce19e343ba69029a95a63caf4f63d81a46c8fd63",
    "ase_lj.LennardJones": "9a8344edbf249ec7b04314097fc62a6f143a8ad403e101946d14660b3d2e76da",
    "ase_lj.LennardJones smooth": "84234a1012c0e750f75d793b19e38cdc57ccab9a33bb1e0763fcfdb82c25d7e4",
    "ase_lj.LennardJones periodic": "70cb3f707dc7d34502b454eb99fb06f62706624153fc520dac8086eda6f38749",
}
# rgpot LJClusterPot cutoff 15 and the other cutoffs the harness passes.
SHIFTS = {
    15.0: "-0x1.790fc2e5a701ap-22",
    40.0: "-0x1.0c6f7a0a455f6p-30",
    2.5: "-0x1.0b5600734bfa5p-6",
    3.0: "-0x1.6719c71783017p-8",
}


@functools.cache
def _starts() -> tuple[tuple[str, np.ndarray], ...]:
    found = []
    for path in CON_ARCHIVES + XYZ_ARCHIVES:
        suffix = ".con" if path in CON_ARCHIVES else ".xyz"
        stored = geometry_archive(ROOT, {"id": path, "input": {"archive_path": path}})
        texts = {}
        with tarfile.open(stored) as packed:
            for member in packed:
                if member.isfile() and member.name.endswith(suffix):
                    texts[member.name] = packed.extractfile(member).read().decode("utf-8")
        for name in sorted(texts):
            positions = surfaces.read_con(texts[name])[0] if suffix == ".con" else pes.read_xyz(texts[name])
            found.append((f"{path}:{name}", positions))
    return tuple(found)


def _bits(energy, gradient) -> bytes:
    values = np.ascontiguousarray(np.asarray(gradient, dtype=np.float64))
    return np.float64(energy).tobytes() + values.tobytes()


def _crystals() -> dict:
    """Rattled crystals with every coordinate a multiple of 2**-10 σ.

    Every squared distance is then exact, so two calculators can differ only
    in the last bits of each term and in the order of their sums. The first
    three see their own images within the cutoff. The atoms of the last two
    are spread over several images, and the last one has vacancies.
    """
    from ase import Atoms

    rng = np.random.default_rng(20261221)
    half = 0.78125  # half the fcc lattice constant: neighbours at 1.105 σ
    corners = np.array(list(itertools.product(range(4), repeat=3)))
    fcc = half * corners[corners.sum(axis=1) % 2 == 0]
    primitive = half * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    skewed = np.array([[1, 2, 0], [0, 1, 0], [1, 0, 1]]) @ primitive
    sheet = np.array([[1.125, 0.0, 0.0], [0.5625, 0.974609375, 0.0], [0.25, 0.125, 6.0]])
    layers = np.array([[0.0, 0.0, 0.0], [0.5625, 0.32421875, 0.91796875]])
    oblique = half * np.array([[4, 0, 0], [2, 4, 2], [0, -2, 4]])

    def rattled(sites, cell, pbc, images=0):
        steps = rng.integers(-64, 65, size=sites.shape) / 1024
        jumps = rng.integers(-images, images + 1, size=sites.shape) * np.asarray(pbc)
        positions = sites + steps + jumps @ cell
        return Atoms(["Ar"] * len(sites), positions=positions, cell=cell, pbc=pbc)

    return {
        "primitive fcc": rattled(np.zeros((1, 3)), skewed, (True, True, True)),
        "slab": rattled(layers, sheet, (True, True, False)),
        "chain": rattled(layers, sheet, (True, False, False)),
        "fcc": rattled(fcc, 4 * half * np.eye(3), (True, True, True), images=1),
        "oblique": rattled(fcc, oblique, (True, True, True), images=2),
    }


CUTOFFS = {"shifted": {"rc": 3.0}, "smooth": SMOOTH}
RESULTS = ("energy", "energies", "forces", "stress", "stresses")


def _periodic(calculator, atoms) -> dict[str, np.ndarray]:
    atoms = atoms.copy()
    atoms.calc = calculator
    atoms.get_potential_energy()
    return {name: np.asarray(calculator.results[name]) for name in RESULTS}


def _periodic_bits(calculator, atoms) -> bytes:
    return b"".join(value.tobytes() for value in _periodic(calculator, atoms).values())


def digests() -> tuple[int, dict[str, str]]:
    found = {name: hashlib.sha256() for name in DIGESTS}
    count = 0
    for _name, positions in _starts():
        count += 1
        for kernel, evaluate in KERNELS.items():
            found[kernel].update(_bits(*evaluate(np.asarray(positions, dtype=np.float64))))
    for atoms in _crystals().values():
        for cutoff in CUTOFFS.values():
            found["ase_lj.LennardJones periodic"].update(
                _periodic_bits(ase_lj.LennardJones(**cutoff), atoms)
            )
    return count, {name: digest.hexdigest() for name, digest in found.items()}


def test_the_builds_are_the_fixed_baseline():
    assert "-march=x86-64-v2" in fastpot._CFLAGS
    assert {"-O2", "-ffp-contract=off", "-fno-fast-math"} <= set(fastpot._CFLAGS)
    loose = {"-march=native", "-O3", "-Ofast", "-ffast-math", "-fopenmp"}
    assert loose.isdisjoint(fastpot._CFLAGS)


def test_every_kernel_has_its_digest_on_every_committed_start():
    assert digests() == (STARTS, DIGESTS)


def test_the_pair_loops_equal_their_python_references():
    assert fastpot.kernels() is not None
    differ = []
    for name, positions in _starts():
        flat = np.asarray(positions, dtype=np.float64).ravel().tolist()
        pairs = (
            (lj.lj_cluster(flat), lj._lj_cluster_python(flat)),
            (
                lj_cut(flat, epsilon=1.0, sigma=1.0, cutoff=40.0),
                _lj_cut_python(flat, epsilon=1.0, sigma=1.0, cutoff=40.0),
            ),
        )
        for native, python in pairs:
            if _bits(*native) != _bits(*python):
                differ.append(name)
    assert differ == []


def test_the_cutoff_shift_rounds_the_sixth_power_once():
    for cutoff, expected in SHIFTS.items():
        ratio = float(Fraction(1.0 / cutoff) ** 6)
        assert lj.lj_shift(1.0, 1.0, cutoff) == 4.0 * ratio * (ratio - 1.0)
        assert lj.lj_shift(1.0, 1.0, cutoff).hex() == expected


def _numpy_power_is_svml() -> bool:
    from numpy._core._multiarray_umath import __cpu_features__

    disabled = set(os.environ.get("NPY_DISABLE_CPU_FEATURES", "").replace(",", " ").split())
    return bool(__cpu_features__.get("X86_V4")) and "X86_V4" not in disabled


def test_shared_pow_is_numpy_power_where_numpy_runs_svml():
    if not _numpy_power_is_svml():
        pytest.skip("np.power runs SVML only on AVX-512 hosts with the X86_V4 dispatch")
    differ = 0
    for _name, positions in _starts():
        delta = positions[:, None, :] - positions[None, :, :]
        upper = np.triu_indices(len(positions), k=1)
        ratio = 1.0 / np.sqrt(np.einsum("ija,ija->ij", delta, delta)[upper])
        differ += int((surfaces.shared_pow(ratio, 6.0) != ratio**6).sum())
    rng = np.random.default_rng(20261103)
    values = rng.uniform(1.0e-3, 4.0, 100_000)
    for exponent in (-1.0, 0.0, 0.5, 1.0, 2.0, 3.0, 6.0, 12.0, -6.0, 2.5):
        differ += int((surfaces.shared_pow(values, exponent) != np.power(values, exponent)).sum())
    assert differ == 0


@pytest.mark.parametrize("cutoff", [{}, SMOOTH], ids=["shifted", "smooth"])
def test_the_ase_calculator_is_ase_where_numpy_runs_svml(cutoff):
    if not _numpy_power_is_svml():
        pytest.skip("np.power runs SVML only on AVX-512 hosts with the X86_V4 dispatch")
    from ase.calculators.lj import LennardJones

    differ = [
        name
        for name, positions in _starts()
        if _bits(*_ase(ase_lj.LennardJones, positions, **cutoff))
        != _bits(*_ase(LennardJones, positions, **cutoff))
    ]
    assert differ == []


def _pair_terms(atoms, centre: int, rc: float, smooth: bool = False):
    """Vectors, energies and force factors of one atom's pairs, over every image in reach."""
    cell = atoms.cell.array
    inverse = np.linalg.inv(cell)
    reach = rc * np.linalg.norm(inverse, axis=0) + np.ptp(atoms.positions @ inverse, axis=0)
    spans = [range(-int(n) - 1, int(n) + 2) if on else (0,) for n, on in zip(reach, atoms.pbc)]
    images = np.array(list(itertools.product(*spans))) @ cell
    vectors = (atoms.positions - atoms.positions[centre] + images[:, None]).reshape(-1, 3)
    r2 = (vectors * vectors).sum(axis=1)
    near = (r2 > 0.0) & (r2 <= rc * rc)
    vectors, r2 = vectors[near], r2[near]
    attraction = 1.0 / (r2 * r2 * r2)
    energies = 4.0 * attraction * (attraction - 1.0)
    factors = -24.0 * attraction * (2.0 * attraction - 1.0) / r2
    if smooth:
        # x runs from 0 at ro² to 1 at rc², and the cutoff is (1 - x)² (1 + 2 x)
        ro2 = (0.66 * rc) ** 2
        x = np.clip((r2 - ro2) / (rc * rc - ro2), 0.0, 1.0)
        cut = (1 - x) ** 2 * (1 + 2 * x)
        factors = cut * factors - 12 * x * (1 - x) / (rc * rc - ro2) * energies
        energies = cut * energies
    else:
        energies = energies - 4.0 * (rc**-12 - rc**-6)
    return vectors, energies, factors


def _exact_sums(atoms, **cutoff) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], int]:
    """The results with every sum exact, the same sums of magnitudes, and the longest sum."""
    voigt = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    volume = abs(np.linalg.det(atoms.cell.array))
    columns = []
    for centre in range(len(atoms)):
        vectors, energies, factors = _pair_terms(atoms, centre, **cutoff)
        virials = np.stack([vectors[:, a] * vectors[:, b] for a, b in voigt], axis=1)
        scaled = factors[:, None]
        columns.append(
            np.column_stack([energies / 2, scaled * vectors, scaled * virials / (2 * volume)])
        )

    def summed(rows):
        return np.array([[math.fsum(column) for column in atom.T] for atom in rows])

    def results(per_atom, totals):
        return {
            "energy": totals[0],
            "energies": per_atom[:, 0],
            "forces": per_atom[:, 1:4],
            "stress": totals[4:],
            "stresses": per_atom[:, 4:],
        }

    sizes = [np.abs(atom) for atom in columns]
    longest = max(len(atom) for atom in columns) + len(columns)
    return (
        results(summed(columns), summed([np.vstack(columns)])[0]),
        results(summed(sizes), summed([np.vstack(sizes)])[0]),
        longest,
    )


def _rounding(count: int, sizes):
    """How far a sum of ``count`` terms may be off, given the sum of their sizes.

    A sum in any order is off by at most count - 1 roundings of that size.
    A term takes fewer than 64 roundings, with 4 units in the last place
    for the power.
    """
    return (count + 64) * 2.0**-53 * sizes


@pytest.mark.parametrize("cutoff", CUTOFFS.values(), ids=CUTOFFS.keys())
@pytest.mark.parametrize("name", _crystals())
def test_periodic_results_are_the_exact_sums_to_rounding(name, cutoff):
    """ASE has to meet the same bound, which checks the reference."""
    from ase.calculators.lj import LennardJones

    atoms = _crystals()[name]
    exact, sizes, longest = _exact_sums(atoms, **cutoff)
    for calculator in (ase_lj.LennardJones, LennardJones):
        found = _periodic(calculator(**cutoff), atoms)
        for result in RESULTS:
            allowed = _rounding(longest, sizes[result])
            assert (np.abs(found[result] - exact[result]) <= allowed).all(), (calculator, result)


def test_the_fcc_crystal_is_its_shell_sum():
    """Energy and stress of a perfect crystal from its neighbour shells.

    The shells of the face-centred cubic lattice are at d √k with the
    coordination numbers of its theta series (OEIS A004015).
    """
    from ase import Atoms

    half, rc = 0.78125, 3.0
    shells = {1: 12, 2: 6, 3: 24, 4: 12, 5: 24, 6: 8, 7: 48}
    d2 = 2 * half * half
    assert 7 * d2 < rc * rc < 8 * d2
    atoms = Atoms("Ar", cell=half * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]]), pbc=True)
    atoms.calc = ase_lj.LennardJones(rc=rc)
    volume = 2 * half**3
    shift = 4 * (rc**-12 - rc**-6)
    energy = energy_size = virial = virial_size = 0.0
    for k, count in shells.items():
        attraction = (k * d2) ** -3
        repulsion = attraction * attraction
        energy += count * (4 * (repulsion - attraction) - shift) / 2
        energy_size += count * (4 * (repulsion + attraction) - shift) / 2
        virial += count * -24 * (2 * repulsion - attraction) / 2
        virial_size += count * 24 * (2 * repulsion + attraction) / 2
    neighbours = sum(shells.values())
    assert abs(atoms.get_potential_energy() - energy) <= _rounding(neighbours, energy_size)
    stress = [virial / 3 / volume] * 3 + [0.0] * 3
    allowed = _rounding(neighbours, virial_size / volume)
    assert (np.abs(atoms.get_stress() - stress) <= allowed).all()


def test_a_periodic_result_does_not_depend_on_what_the_calculator_ran_before():
    for name, atoms in _crystals().items():
        used = ase_lj.LennardJones(rc=3.0)
        before = atoms.copy()
        before.calc = used
        before.pbc = False
        before.get_potential_energy()
        before.pbc = atoms.pbc
        # closer than the skin, so the list built here is kept for the crystal
        before.positions += 0.125
        before.positions[0] -= 0.25
        before.get_potential_energy()
        builds = used.nl.nupdates
        fresh = ase_lj.LennardJones(rc=3.0)
        assert _periodic_bits(used, atoms) == _periodic_bits(fresh, atoms), name
        assert used.nl.nupdates == builds, name


def _dispatch_targets() -> str:
    from numpy._core._multiarray_umath import __cpu_dispatch__

    return " ".join(__cpu_dispatch__)


@pytest.mark.parametrize(
    "toggles",
    [
        {"GLIBC_TUNABLES": "glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F"},
        {"NPY_DISABLE_CPU_FEATURES": "dispatch"},
        {"GLIBC_TUNABLES": "glibc.cpu.hwcaps=-AVX2,-FMA,-AVX512F", "NPY_DISABLE_CPU_FEATURES": "dispatch"},
    ],
    ids=["glibc-baseline", "numpy-baseline", "both"],
)
def test_cpu_dispatch_does_not_change_a_bit(toggles):
    env = dict(os.environ)
    for key, value in toggles.items():
        env[key] = _dispatch_targets() if value == "dispatch" else value
    script = (
        "import json, runpy; "
        f"print(json.dumps(runpy.run_path({str(Path(__file__))!r})['digests']()))"
    )
    done = subprocess.run(
        [sys.executable, "-c", script],
        env=env,
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    count, found = json.loads(done.stdout)
    assert (count, found) == (STARTS, DIGESTS)
