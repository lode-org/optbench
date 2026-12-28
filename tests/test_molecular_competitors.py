"""Protocol pieces that do not need the traced UMA packages."""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from optbench.engines.molecular.potential import read_con
from optbench.engines.molecular.protocol import (
    FMAX_EV_A,
    classify_frequencies,
    seeded_displacement,
)


def test_displacement_is_the_hundredth_angstrom_gaussian():
    expected = np.random.default_rng(3).normal(0.0, 0.01, size=(4, 3))
    got = seeded_displacement((4, 3), 3)
    np.testing.assert_array_equal(got, expected)
    other = seeded_displacement((4, 3), 4)
    assert not np.array_equal(got, other)


def test_frequency_counts_use_the_fifty_cm_cut():
    frequencies = np.array([-80.0, -20.0, 10.0, 400.0])
    imaginary, unresolved = classify_frequencies(frequencies, 50.0)
    assert imaginary == 1
    assert unresolved == 2


def test_con_reader_keeps_baker_atom_order():
    atoms, box = read_con(ROOT / "inputs" / "molecular" / "baker-chan" / "01_hcn" / "reactant.con")
    assert atoms.get_chemical_symbols() == ["C", "N", "H"]
    assert len(atoms) == 3
    assert box is None


def test_acceptance_uses_the_native_rule(tmp_path):
    from optbench.engines.molecular.protocol import campaign_accepted

    report = {
        "max_force_eV_per_A": FMAX_EV_A - 1e-4,
        "force_l2_eV_per_A": 0.01,
        "n_imaginary": 1,
        "n_unresolved_vibrational_modes": 0,
    }
    assert campaign_accepted("baker", report, True)
    assert not campaign_accepted("baker", report, False)
    report["n_imaginary"] = 2
    assert not campaign_accepted("birkholz", report, True)


def test_sella_records_in_process_time(tmp_path):
    pytest.importorskip("sella")
    from ase.calculators.calculator import Calculator, all_changes
    from optbench.engines.molecular.arms import run_sella

    class Radial(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            delta = atoms.positions[1] - atoms.positions[0]
            radius = np.linalg.norm(delta)
            value = radius - 0.74
            derivative = 4 * value**3 - 2 * value
            force = derivative * delta / radius
            self.results = {
                "energy": float(value**4 - value * value),
                "forces": np.array([force, -force]),
            }

    reactant = Atoms("H2", positions=[[0, 0, 0], [0.4, 0, 0]])
    product = Atoms("H2", positions=[[0, 0, 0], [1.1, 0, 0]])
    row = run_sella(reactant, product, Radial(), 0, 1, 1, tmp_path, "baker")
    assert row["force_calls"] >= 1
    assert row["wall_s"] >= 0
    assert "numpy global seed" in row["geometry_note"]


def test_counting_calculator_survives_a_copy():
    import copy

    from ase.calculators.calculator import Calculator, all_changes
    from optbench.engines.molecular.protocol import CountingCalculator

    class Flat(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            self.results = {
                "energy": float(np.sum(atoms.positions ** 2)),
                "forces": -2.0 * atoms.positions,
            }

    counter = CountingCalculator(Flat())
    atoms = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.7, 0.0, 0.0]])
    atoms.calc = counter.calc
    atoms.get_forces()
    copied = copy.deepcopy(counter.calc)
    moved = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.9, 0.0, 0.0]])
    moved.calc = copied
    moved.get_forces()
    assert copied is counter.calc
    assert counter.n_calls == 2


def test_pin_one_thread_shrinks_a_loaded_blas_pool():
    import os

    from optbench.engines.molecular.protocol import _blas_pool_sizes, _limit_loaded_blas, pin_one_thread

    np.linalg.svd(np.eye(8))
    assert _blas_pool_sizes()
    width = 4 if (os.cpu_count() or 1) > 1 else 1
    _limit_loaded_blas(width)
    assert max(_blas_pool_sizes()) == width
    pin_one_thread()
    assert max(_blas_pool_sizes()) == 1


def test_pin_one_thread_leaves_scipy_svd_usable():
    """Torch's libgomp must not own the LAPACK symbols SciPy loads next."""
    script = """
from optbench.engines.molecular.protocol import pin_one_thread
pin_one_thread()
from scipy.linalg import svdvals
import numpy as np
print(float(svdvals(np.eye(3))[0]))
"""
    env = os.environ.copy()
    env["PYTHONPATH"] = str(ROOT)
    done = subprocess.run(
        [sys.executable, "-c", script],
        check=True,
        capture_output=True,
        text=True,
        env=env,
        timeout=60,
    )
    assert done.stdout.strip().startswith("1")


def test_counting_calculator_constructs_on_ase_326():
    """ASE 3.26 reads a positional Calculator argument as a restart path."""
    from optbench.engines.molecular.protocol import CountingCalculator

    class Base:
        def __init__(self):
            self.results = {}

        def calculate(self, atoms=None, properties=None, system_changes=None):
            self.results = {"energy": 0.0, "forces": [[0.0, 0.0, 0.0]]}

    counter = CountingCalculator(Base())
    atoms = Atoms("H", positions=[[0.0, 0.0, 0.0]])
    atoms.calc = counter.calc
    assert atoms.get_potential_energy() == 0.0
    assert counter.n_calls == 1


@pytest.mark.parametrize("last", ["center", "endpoint"])
def test_a_cached_endpoint_is_not_scored_as_the_center(last):
    """A dimer evaluates its endpoints through the calculator of its center."""
    from molecular_fixture import RadialSaddle
    from optbench.engines.molecular.arms import _finish
    from optbench.engines.molecular.protocol import CountingCalculator, atomic_fmax

    counter = CountingCalculator(RadialSaddle())
    forces = {}
    for name in ("endpoint", "center") if last == "center" else ("center", "endpoint"):
        atoms = Atoms("H2", positions=[[0.0, 0.0, 0.0], [{"center": 0.75, "endpoint": 0.80}[name], 0.0, 0.0]])
        atoms.calc = counter.calc
        forces[name] = atomic_fmax(atoms.get_forces())
        if name == "center":
            center = atoms
    assert forces["center"] < FMAX_EV_A < forces["endpoint"]
    row = _finish("baker", center, counter, counter.n_calls, 0.1, True, "protocol fmax")
    assert row["fmax_eV_A"] == forces["center"]
    assert row["n_imaginary"] == 1
    assert row["accepted"] is True
    assert row["force_calls"] == 2
    # The index-one check costs 13 calls. A stale result costs one more.
    assert row["validation_calls"] == (13 if last == "center" else 14)
    assert counter.n_calls == row["force_calls"] + row["validation_calls"]


def test_geometric_neb_scores_the_optimized_band(tmp_path, monkeypatch):
    """A minimum band, so the search returns without the UMA packages.

    The middle atom of the product is moved, so the eleven images differ.
    Equal images share one cached force call, and the count is then no pass.
    One pass is 11 calls, and the stepped band adds more.
    """
    pytest.importorskip("geometric")
    from ase.calculators.calculator import Calculator, all_changes
    import geometric.neb as geometric_neb
    import geometric.params as geometric_params
    from geometric.nifty import bohr2ang
    from optbench.engines.molecular.arms import run_geometric_neb
    from optbench.engines.molecular.protocol import FMAX_EV_A, WALL_S, atomic_fmax

    assert FMAX_EV_A == 0.0514
    assert WALL_S == 600

    class Valley(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            pos = np.asarray(atoms.positions, dtype=float)
            forces = np.zeros_like(pos)
            energy = 0.0
            for left, right, target in ((0, 1, 1.1), (1, 2, 1.1), (0, 2, 2.2)):
                delta = pos[right] - pos[left]
                radius = float(np.linalg.norm(delta))
                stretch = radius - target
                energy += stretch * stretch
                pair = 2.0 * stretch * delta / radius
                forces[left] += pair
                forces[right] -= pair
            self.results = {"energy": float(energy), "forces": forces}

    def image_choice(frames):
        chosen_force = None
        highest = None
        for positions in frames[1:-1]:
            probe = Atoms("H3", positions=positions)
            probe.calc = Valley()
            energy = float(probe.get_potential_energy())
            if highest is None or energy >= highest:
                highest = energy
                chosen_force = atomic_fmax(probe.get_forces())
        return chosen_force

    seen = {}
    real_params = geometric_params.NEBParams

    class RecordingParams(real_params):
        def __init__(self, **kwargs):
            seen.update(kwargs)
            super().__init__(**kwargs)

    captured = {}
    real_optimize = geometric_neb.OptimizeChain

    def recording_optimize(chain, engine, params, *args, **kwargs):
        result = real_optimize(chain, engine, params, *args, **kwargs)
        optimized = result[0]

        def frames(band):
            return np.array([
                np.asarray(structure.get_cartesians(), dtype=float).reshape(-1, 3) * bohr2ang
                for structure in band.Structures
            ])

        captured["caller"] = frames(chain)
        captured["returned"] = frames(optimized)
        return result

    monkeypatch.setattr(geometric_params, "NEBParams", RecordingParams)
    monkeypatch.setattr(geometric_neb, "OptimizeChain", recording_optimize)
    reactant = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [2.2, 0.0, 0.0]])
    product = reactant.copy()
    product.positions[1, 1] = 0.6
    row = run_geometric_neb(reactant, product, Valley(), 0, 1, 1, tmp_path, "baker")
    assert "traceback" not in row
    assert row["wall_s"] < 60
    assert row["force_calls"] > 11
    assert np.max(np.abs(captured["returned"] - captured["caller"])) > 1e-3
    returned = image_choice(captured["returned"])
    caller = image_choice(captured["caller"])
    assert abs(returned - caller) > 1e-3
    assert row["fmax_eV_A"] == pytest.approx(returned, abs=1e-6)
    assert "neb_maxcyc" in row["geometry_note"]
    assert row["stop_reason"] == "geometric neb rms gradient"
    assert seen["neb_maxcyc"] == 100000
    assert "maxcyc" not in seen
    assert seen["maxg"] == 0.05
    assert seen["avgg"] == 0.025
    for key, value in {
        "images": 11,
        "plain": 0,
        "guessk": 0.05,
        "guessw": 0.1,
        "nebk": 1.0,
        "neb_history": 1,
        "climb": 0.5,
        "ncimg": 1,
        "optep": False,
        "align": True,
        "epsilon": 1e-5,
        "verbose": False,
        "trust": 0.1,
        "tmax": 0.3,
        "tmin": 1.2e-3,
        "skip": False,
        "bigchem": False,
    }.items():
        assert seen[key] == value
    assert seen["prefix"]
    assert seen["xyzout"]


def test_geometric_neb_stops_when_the_alarm_is_swallowed(tmp_path, monkeypatch):
    """A library that swallows the first alarm still meets the wall."""
    pytest.importorskip("geometric")
    import time

    from ase.calculators.calculator import Calculator, all_changes
    import geometric.neb as geometric_neb
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    class Valley(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            pos = np.asarray(atoms.positions, dtype=float)
            forces = np.zeros_like(pos)
            energy = 0.0
            for left, right, target in ((0, 1, 1.1), (1, 2, 1.1), (0, 2, 2.2)):
                delta = pos[right] - pos[left]
                radius = float(np.linalg.norm(delta))
                stretch = radius - target
                energy += stretch * stretch
                pair = 2.0 * stretch * delta / radius
                forces[left] += pair
                forces[right] -= pair
            self.results = {"energy": float(energy), "forces": forces}

    real_optimize = geometric_neb.OptimizeChain

    def swallowing_optimize(chain, engine, params, save_callback=None):
        swallowed = 0
        started = time.monotonic()
        while time.monotonic() - started < 8.0:
            try:
                time.sleep(0.05)
                if save_callback is not None:
                    save_callback(chain)
            except TimeoutError:
                swallowed += 1
                if swallowed > 1:
                    raise
            if swallowed == 1:
                continue
            if swallowed == 0 and time.monotonic() - started > 3.0:
                break
        return real_optimize(chain, engine, params, save_callback=save_callback)

    monkeypatch.setattr(arms, "WALL_S", 1)
    monkeypatch.setattr(protocol, "WALL_S", 1)
    monkeypatch.setattr(geometric_neb, "OptimizeChain", swallowing_optimize)
    reactant = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [2.2, 0.0, 0.0]])
    product = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.2, 0.2, 0.0], [2.1, 0.0, 0.1]])
    started = time.monotonic()
    row = arms.run_geometric_neb(reactant, product, Valley(), 0, 1, 1, tmp_path, "baker")
    elapsed = time.monotonic() - started
    assert row["stop_reason"].startswith("TimeoutError")
    assert elapsed < 5.0


def _chain_names(work):
    folder = work / "neb_tmp"
    if not folder.exists():
        return []
    return sorted(path.name for path in folder.glob("chain_*.xyz"))


def test_geometric_neb_stops_when_the_energy_call_swallows_the_alarm(tmp_path, monkeypatch):
    """The real chain stops when the energy call swallows the one-shot alarm."""
    pytest.importorskip("geometric")
    import time

    from ase.calculators.calculator import Calculator, all_changes
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    monkeypatch.chdir(tmp_path)

    class Swallow(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            if time.monotonic() - started > 8.0:
                raise RuntimeError("chain files kept going after the wall")
            super().calculate(atoms, properties, system_changes)
            try:
                time.sleep(0.08)
            except TimeoutError:
                pass
            pos = np.asarray(atoms.positions, dtype=float)
            forces = np.zeros_like(pos)
            energy = 0.0
            for left, right, target in ((0, 1, 1.1), (1, 2, 1.1), (0, 2, 2.2)):
                delta = pos[right] - pos[left]
                radius = float(np.linalg.norm(delta))
                stretch = radius - target
                energy += stretch * stretch
                pair = 2.0 * stretch * delta / max(radius, 1e-8)
                forces[left] += pair
                forces[right] -= pair
            self.results = {"energy": float(energy), "forces": forces}

    monkeypatch.setattr(arms, "WALL_S", 1)
    monkeypatch.setattr(protocol, "WALL_S", 1)
    reactant = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [2.2, 0.0, 0.0]])
    product = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.2, 0.2, 0.0], [2.1, 0.0, 0.1]])
    started = time.monotonic()
    row = arms.run_geometric_neb(reactant, product, Swallow(), 0, 1, 1, tmp_path, "baker")
    elapsed = time.monotonic() - started
    names = _chain_names(tmp_path)
    assert row["stop_reason"].startswith("TimeoutError")
    assert elapsed < 5.0
    # A busy machine can reach the wall before the first chain file.
    assert all(name < "chain_0020.xyz" for name in names)


def test_geometric_neb_stops_when_a_cached_step_swallows_the_alarm(tmp_path, monkeypatch):
    """A cached gradient skips the calculator and the bare except swallows the alarm."""
    pytest.importorskip("geometric")
    import time

    from ase.calculators.calculator import Calculator, all_changes
    import geometric.engine as geometric_engine
    import geometric.neb as geometric_neb
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    monkeypatch.chdir(tmp_path)

    class Valley(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            pos = np.asarray(atoms.positions, dtype=float)
            forces = np.zeros_like(pos)
            energy = 0.0
            for left, right, target in ((0, 1, 1.1), (1, 2, 1.1), (0, 2, 2.2)):
                delta = pos[right] - pos[left]
                radius = float(np.linalg.norm(delta))
                stretch = radius - target
                energy += stretch * stretch
                pair = 2.0 * stretch * delta / max(radius, 1e-8)
                forces[left] += pair
                forces[right] -= pair
            self.results = {"energy": float(energy), "forces": forces}

    real_calc = geometric_engine.Engine.calc
    seen = {"n": 0}
    last = {}

    def cached_calc(self, coords, dirname, read_data=False, copydir=None):
        # Each image reuses its own stored result. One result for every
        # image makes a singular step, and geomeTRIC retries that SVD until
        # RecursionError, which is not the wall.
        seen["n"] += 1
        if time.monotonic() - started > 8.0:
            raise RuntimeError("chain files kept going after the wall")
        if seen["n"] > 11 and dirname in last:
            return last[dirname]
        last[dirname] = real_calc(self, coords, dirname, read_data=read_data, copydir=copydir)
        return last[dirname]

    def slow_climb(self, cycle):
        try:
            time.sleep(0.3)
        except TimeoutError:
            pass

    monkeypatch.setattr(arms, "WALL_S", 1)
    monkeypatch.setattr(protocol, "WALL_S", 1)
    monkeypatch.setattr(geometric_engine.Engine, "calc", cached_calc)
    monkeypatch.setattr(geometric_neb.ElasticBand, "SaveClimbingImages", slow_climb)
    reactant = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0], [2.2, 0.0, 0.0]])
    product = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.2, 0.2, 0.0], [2.1, 0.0, 0.1]])
    started = time.monotonic()
    row = arms.run_geometric_neb(reactant, product, Valley(), 0, 1, 1, tmp_path, "baker")
    elapsed = time.monotonic() - started
    names = _chain_names(tmp_path)
    assert row["stop_reason"].startswith("TimeoutError")
    assert elapsed < 4.0
    # A busy machine can reach the wall before the first chain file.
    assert all(name < "chain_0010.xyz" for name in names)
    assert not list(tmp_path.glob("HT.v_*.txt"))


def test_geometric_neb_writes_no_chain_after_the_wall(tmp_path, monkeypatch):
    """The real chain loop, with the alarm often landing in the bare except.

    The chain files are measured, not the stored wall_s.
    A chain file left by an earlier attempt is removed before the search.
    """
    pytest.importorskip("geometric")
    import time

    from ase.build import molecule
    from ase.calculators.emt import EMT
    import geometric.neb as geometric_neb
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    monkeypatch.chdir(tmp_path)
    wall = 2
    real_save = geometric_neb.ElasticBand.SaveClimbingImages
    saved_at = []

    def slow_save(self, cycle):
        stop = time.monotonic() + 0.2
        while time.monotonic() < stop:
            pass
        result = real_save(self, cycle)
        saved_at.append(time.monotonic())
        return result

    monkeypatch.setattr(geometric_neb.ElasticBand, "SaveClimbingImages", slow_save)
    monkeypatch.setattr(arms, "WALL_S", wall)
    monkeypatch.setattr(protocol, "WALL_S", wall)
    stale = tmp_path / "neb_tmp" / "chain_0999.xyz"
    stale.parent.mkdir()
    stale.write_text("0\nstale\n")
    reactant = molecule("butadiene")
    product = reactant.copy()
    product.set_dihedral(0, 1, 2, 3, 0.0)
    started = time.monotonic()
    started_wall = time.time()
    row = arms.run_geometric_neb(reactant, product, EMT(), 0, 1, 1, tmp_path, "baker")
    assert row["stop_reason"].startswith("TimeoutError")
    assert row["search_elapsed_s"] < wall + 0.5
    assert row["search_realtime_s"] < wall + 0.5
    assert not stale.exists()
    # A busy machine can reach the wall before two chain files exist.
    saved = sorted((tmp_path / "neb_tmp").glob("chain_*.xyz"))
    assert all(stamp - started < wall + 0.5 for stamp in saved_at)
    assert all(path.stat().st_mtime - started_wall < wall + 0.5 for path in saved)


def test_geometric_neb_wall_does_not_restart_the_svd_step(tmp_path, monkeypatch):
    """geomeTRIC retries invert_svd after any exception and dumps HT.v files.

    An alarm that lands in that retry restarts the step instead of ending it.
    The search stops on the deadline checks and leaves no such dump.
    """
    pytest.importorskip("geometric")
    import time

    from ase.build import molecule
    from ase.calculators.emt import EMT
    import geometric.step as geometric_step
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    monkeypatch.chdir(tmp_path)
    wall = 2
    real_invert = geometric_step.invert_svd

    def slow_invert(matrix, *args, **kwargs):
        stop = time.monotonic() + 0.4
        while time.monotonic() < stop:
            pass
        return real_invert(matrix, *args, **kwargs)

    monkeypatch.setattr(geometric_step, "invert_svd", slow_invert)
    monkeypatch.setattr(arms, "WALL_S", wall)
    monkeypatch.setattr(protocol, "WALL_S", wall)
    reactant = molecule("butadiene")
    product = reactant.copy()
    product.set_dihedral(0, 1, 2, 3, 0.0)
    row = arms.run_geometric_neb(reactant, product, EMT(), 0, 1, 1, tmp_path, "baker")
    assert row["stop_reason"].startswith("TimeoutError")
    assert not list(tmp_path.glob("HT.v_*.txt"))
    assert row["search_elapsed_s"] < wall + 1.5


def test_geometric_neb_stops_a_persistent_svd_failure(tmp_path, monkeypatch):
    """A persistent LinAlgError stops on the wall after invert_svd has run, with no HT.v dump."""
    pytest.importorskip("geometric")
    import time

    import numpy as np
    from ase.build import molecule
    from ase.calculators.emt import EMT
    import geometric.neb as geometric_neb
    import geometric.step as geometric_step
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    monkeypatch.chdir(tmp_path)
    wall = 1
    step_delta = geometric_step.get_delta_prime_trm
    neb_delta = geometric_neb.get_delta_prime_trm

    calls = {"n": 0}

    def failing_invert(matrix, *args, **kwargs):
        calls["n"] += 1
        time.sleep(0.05)
        raise np.linalg.LinAlgError("SVD did not converge")

    monkeypatch.setattr(geometric_step, "invert_svd", failing_invert)
    monkeypatch.setattr(arms, "WALL_S", wall)
    monkeypatch.setattr(protocol, "WALL_S", wall)
    reactant = molecule("butadiene")
    product = reactant.copy()
    product.set_dihedral(0, 1, 2, 3, 0.0)
    row = arms.run_geometric_neb(reactant, product, EMT(), 0, 1, 1, tmp_path, "baker")
    assert row["stop_reason"].startswith("TimeoutError")
    assert calls["n"] >= 1
    assert row["search_elapsed_s"] < wall + 1.0
    assert not list(tmp_path.glob("HT.v_*.txt"))
    assert geometric_step.get_delta_prime_trm is step_delta
    assert geometric_neb.get_delta_prime_trm is neb_delta


def test_geometric_neb_stops_a_fast_persistent_svd_failure(tmp_path, monkeypatch):
    """A fast persistent LinAlgError stops on the wall, without RecursionError or HT.v dumps."""
    pytest.importorskip("geometric")
    import sys

    from ase.build import molecule
    from ase.calculators.emt import EMT
    import geometric.neb as geometric_neb
    import geometric.step as geometric_step
    from optbench.engines.molecular import arms
    from optbench.engines.molecular import protocol

    monkeypatch.chdir(tmp_path)
    wall = 8
    limit = sys.getrecursionlimit()
    calls = {"n": 0}
    step_delta = geometric_step.get_delta_prime_trm
    neb_delta = geometric_neb.get_delta_prime_trm

    def failing_invert(matrix, *args, **kwargs):
        calls["n"] += 1
        raise np.linalg.LinAlgError("SVD did not converge")

    monkeypatch.setattr(geometric_step, "invert_svd", failing_invert)
    monkeypatch.setattr(arms, "WALL_S", wall)
    monkeypatch.setattr(protocol, "WALL_S", wall)
    reactant = molecule("butadiene")
    product = reactant.copy()
    product.set_dihedral(0, 1, 2, 3, 0.0)
    sys.setrecursionlimit(400)
    try:
        row = arms.run_geometric_neb(reactant, product, EMT(), 0, 1, 1, tmp_path, "baker")
    finally:
        sys.setrecursionlimit(limit)
    assert row["stop_reason"].startswith("TimeoutError")
    assert "RecursionError" not in row["stop_reason"]
    assert calls["n"] > 400
    assert row["search_elapsed_s"] >= wall
    assert row["search_elapsed_s"] < wall + 1.0
    assert not list(tmp_path.glob("HT.v_*.txt"))
    assert geometric_step.get_delta_prime_trm is step_delta
    assert geometric_neb.get_delta_prime_trm is neb_delta
