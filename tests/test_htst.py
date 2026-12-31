"""The hTST reducer against the archived 2014 tables, and the eam_al kernel."""

import gzip
import math
import os
import sys
from pathlib import Path
from types import ModuleType

import pytest

np = pytest.importorskip("numpy")

from optbench import htst_eon, potentials
from optbench.campaign import geometry_archive
from optbench.con_reader import read_geometry
from optbench.dat import parse, parse_lenient
from optbench.htst import (
    HTST_CURVATURE_TO_FREQUENCY,
    Process,
    Search,
    format_barrier_force_calls,
    format_jobs,
    format_rate_force_calls,
    harmonic_prefactor,
    metric_lines,
    parse_processtable,
    reduce_htst,
    reduce_tables,
    spec_from_problem,
)
from optbench.pes import morse_pt
from optbench.potentials import eam_al
from optbench.problems import load_problem

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "tests" / "data" / "htst"

# eOn client/unit_tests point_eam_al.dat, Catch Approx tolerances 1e-4 and 1e-3.
FCC_ENERGY = -5.217864
FCC_MAX_FORCE = 0.968647


def _gz(name: str) -> str:
    with gzip.open(DATA / name, "rt", encoding="utf-8") as handle:
        return handle.read()


def _archived(entry: str) -> dict[str, str]:
    text = (ROOT / "archive" / "entries" / "hTST" / entry / "benchmark.dat").read_text(encoding="utf-8")
    fields, duplicates = parse_lenient(text)
    windows = [fields["average"]]
    windows.extend(item["also"] for item in duplicates if item["key"] == "average")
    fields = dict(fields)
    fields["barrier_windows"] = windows[0].split()[-1]
    fields["rate_windows"] = windows[1].split()[-1]
    return fields


def _assert_published(reduction, fields: dict[str, str]) -> None:
    assert format_jobs(reduction.barrier_jobs_mean) == fields["barrier_jobs"].strip()
    assert format_barrier_force_calls(reduction.barrier_force_calls_mean) == fields["barrier_force_calls"].strip()
    assert format_jobs(reduction.rate_jobs_mean) == fields["rate_jobs"].strip()
    assert format_rate_force_calls(reduction.rate_force_calls_mean).strip() == fields["rate_force_calls"].strip()
    assert str(reduction.barrier_windows) == fields["barrier_windows"]
    assert str(reduction.rate_windows) == fields["rate_windows"]
    assert reduction.missed_barriers == []
    assert reduction.unexpected_barriers == []


def test_al_dimer_cg_matches_the_2014_table():
    problem = load_problem(ROOT / "problems" / "hTST" / "Al.toml")
    reduction = reduce_tables(
        _gz("al-eon-dimer-cg-processtable.gz"),
        _gz("al-eon-dimer-cg-search_results.txt.gz"),
        spec_from_problem(problem),
    )
    _assert_published(reduction, _archived("Al/eon-dimer-cg"))
    assert reduction.reference_ids == [0, 1, 2, 3, 4, 5, 6, 7]
    assert reduction.searches == 30997
    assert reduction.last_barrier == 7
    assert reduction.last_rate == 26
    process = reduction.processes[0]
    assert process.id == 0
    assert process.saddle_energy == pytest.approx(-1206.45379)
    assert process.prefactor == pytest.approx(1.2e12)
    assert process.barrier == pytest.approx(0.372)
    assert process.rate == pytest.approx(6.75195e5)
    text = "\n".join(metric_lines(reduction)) + "\n"
    parsed = parse(text)
    assert parsed["barrier_jobs"] == "48"
    assert parsed["barrier_force_calls"] == "2.887e+04"
    assert parsed["barrier_windows"] == "639"
    assert parsed["rate_jobs"] == "1511"
    assert parsed["rate_force_calls"] == "8.979e+05"
    assert parsed["rate_windows"] == "20"
    assert reduction.barrier_evaluations_mean > reduction.barrier_force_calls_mean
    assert reduction.barrier_evaluations[0] > reduction.barrier_force_calls[0]


def test_a_partial_reference_set_does_not_close_a_window():
    problem = load_problem(ROOT / "problems" / "hTST" / "Al.toml")
    process = Process(
        id=4,
        saddle_energy=-1206.45,
        prefactor=1.2e12,
        barrier=0.372,
        barrier_raw=0.37202,
        rate=6.75e5,
        repeats=0,
    )
    search = Search(force_calls=10, barrier=0.37202, status="good", process_id=4)
    reduction = reduce_htst([process], [search], spec_from_problem(problem))
    assert reduction.missed_barriers
    assert reduction.barrier_windows == 0
    assert reduction.reference_ids == [4]


def test_al_dimer_cg2_matches_the_2014_table():
    problem = load_problem(ROOT / "problems" / "hTST" / "Al.toml")
    reduction = reduce_tables(
        _gz("al-eon-dimer-cg2-processtable.gz"),
        _gz("al-eon-dimer-cg2-search_results.txt.gz"),
        spec_from_problem(problem),
    )
    _assert_published(reduction, _archived("Al/eon-dimer-cg2"))
    assert reduction.reference_ids == [0, 2, 3, 4, 5, 6, 8, 9]
    assert reduction.searches == 20000


def test_pt_processtable_names_the_fifteen_reference_barriers():
    problem = load_problem(ROOT / "problems" / "hTST" / "Pt.toml")
    processes = parse_processtable(_gz("pt-eon-dimer-cg-processtable.gz"))
    reduction = reduce_htst(processes, [], spec_from_problem(problem))
    assert reduction.reference_ids == [5, 6, 9, 10, 12, 14, 15, 18, 21, 24, 30, 35, 38, 42, 43]
    assert reduction.missed_barriers == []
    process = next(row for row in processes if row.id == 5)
    assert process.saddle_energy == pytest.approx(-1774.80236)
    assert process.prefactor == pytest.approx(1.0e12)
    assert process.barrier == pytest.approx(0.989)
    assert process.rate == pytest.approx(7.60277e4)


def test_pt_stored_search_log_is_shorter_than_the_published_row():
    """The archived search_results.txt has 10000 lines.

    The published benchmark.dat averages 13 barrier windows and 276 rate
    windows. That longer log is not in the archive. This locks the reducer
    on the file that is.
    """
    problem = load_problem(ROOT / "problems" / "hTST" / "Pt.toml")
    reduction = reduce_tables(
        _gz("pt-eon-dimer-cg-processtable.gz"),
        _gz("pt-eon-dimer-cg-search_results.txt.gz"),
        spec_from_problem(problem),
    )
    published = _archived("Pt/eon-dimer-cg")
    assert reduction.barrier_windows == 4
    assert reduction.rate_windows == 48
    assert format_jobs(reduction.barrier_jobs_mean) == "1675"
    assert format_barrier_force_calls(reduction.barrier_force_calls_mean) == "6.360e+05"
    assert format_jobs(reduction.rate_jobs_mean) == "206"
    assert format_rate_force_calls(reduction.rate_force_calls_mean).strip() == "7.853e+04"
    assert format_jobs(reduction.barrier_jobs_mean) != published["barrier_jobs"].strip()
    assert published["barrier_windows"] == "13"
    assert published["rate_windows"] == "276"


def test_rate_window_uses_the_constant_prefactor():
    spec = spec_from_problem(load_problem(ROOT / "problems" / "hTST" / "Al.toml"))
    spec = type(spec)(
        barriers=(0.1,),
        rate_ref=5.0,
        temperature=spec.temperature,
        prefactor=5.0,
        barrier_ceiling=1.0,
        kb=spec.kb,
        rate_accuracy=0.999,
    )
    processes = [
        Process(
            id=0,
            saddle_energy=0.0,
            prefactor=1.0,
            barrier=0.1,
            barrier_raw=0.1,
            rate=0.0,
            repeats=0,
        )
    ]
    searches = [Search(force_calls=1, barrier=0.0, status="good", process_id=0)]
    reduction = reduce_htst(processes, searches, spec)
    assert reduction.rate_windows == 1
    assert reduction.barrier_windows == 1
    assert reduction.barrier_force_calls == [1]


def test_a_search_prefactor_changes_the_rate_window():
    spec = spec_from_problem(load_problem(ROOT / "problems" / "hTST" / "Al.toml"))
    narrow = type(spec)(
        barriers=(1.0,),
        rate_ref=25.0,
        temperature=300.0,
        prefactor=10.0,
        barrier_ceiling=2.0,
        kb=spec.kb,
        rate_accuracy=0.999,
    )
    processes = [
        Process(0, 0.0, 10.0, 1.0, 1.0, 1.0, 0),
    ]
    plain = [
        Search(1, 0.0, "good", 0),
        Search(1, 0.0, "good", 1),
        Search(1, 0.0, "good", 2),
    ]
    with_prefactor = [
        Search(1, 0.0, "good", 0, prefactor=30.0),
        Search(1, 0.0, "good", 1),
        Search(1, 0.0, "good", 2),
    ]
    assert reduce_htst(processes, plain, narrow).rate_jobs == [3]
    assert reduce_htst(processes, with_prefactor, narrow).rate_jobs == [1]


def test_harmonic_prefactor_matches_the_eon_product():
    value = harmonic_prefactor([4.0, 9.0], [-1.0, 4.0])
    expected = 3.0 / (2.0 * math.pi * HTST_CURVATURE_TO_FREQUENCY)
    assert value == pytest.approx(expected)
    assert harmonic_prefactor([-0.1, 1.0], [-1.0, 1.0]) == -1.0
    assert harmonic_prefactor([1.0, 1.0], [1.0, 1.0]) == -1.0
    assert harmonic_prefactor([1.0, 1.0], [-1.0, -0.2]) == -1.0
    assert harmonic_prefactor([1.0], [-1.0, 1.0]) == -1.0


def _fcc():
    coords = np.array(
        [
            [7.975, 7.975, 7.975],
            [10.0, 10.0, 7.975],
            [10.0, 7.975, 10.0],
            [7.975, 10.0, 10.0],
        ]
    )
    return coords, np.array([20.0, 20.0, 20.0])


def test_al_problem_names_eam_al():
    problem = load_problem(ROOT / "problems" / "hTST" / "Al.toml")
    assert problem["potential"]["evaluator"] == "eam_al"


def test_eam_al_matches_the_fcc_reference():
    pytest.importorskip("rgpot")
    coords, box = _fcc()
    energy, gradient = eam_al(coords, box)
    forces = -gradient.reshape(-1, 3)
    assert energy == pytest.approx(FCC_ENERGY, abs=1e-4)
    assert np.max(np.linalg.norm(forces, axis=1)) == pytest.approx(FCC_MAX_FORCE, abs=1e-3)
    flat_energy, flat_gradient = eam_al(coords.reshape(-1), box)
    assert type(flat_energy) is float
    assert flat_energy == energy
    assert flat_gradient.shape == (12,)
    assert np.array_equal(flat_gradient, gradient)


def test_eam_al_matches_the_2014_reactant_energy():
    """The archived start is the relaxed reactant of the 2014 table."""
    pytest.importorskip("rgpot")
    problem = load_problem(ROOT / "problems" / "hTST" / "Al.toml")
    start = read_geometry(geometry_archive(ROOT, problem).read_text(encoding="utf-8"))
    process = parse_processtable(_gz("al-eon-dimer-cg-processtable.gz"))[0]
    energy, gradient = eam_al(start.positions, start.cell)
    assert energy == pytest.approx(process.saddle_energy - process.barrier_raw, abs=2e-5)
    free = gradient.reshape(-1, 3)[~start.fixed]
    assert np.max(np.linalg.norm(free, axis=1)) < problem["convergence"]["force_norm"]


def test_client_kernel_wraps_atoms_and_ignores_the_client_numbers():
    pytest.importorskip("rgpot")
    coords, box = _fcc()
    energy, gradient = eam_al(coords, box)
    moved = coords - 9.0
    moved[0] += box
    same_energy, forces = htst_eon._eam_kernel(tuple(moved.reshape(-1)), [1] * 4, np.diag(box).reshape(-1))
    assert same_energy == pytest.approx(energy, abs=1e-9)
    assert forces == pytest.approx(-gradient, abs=1e-9)


@pytest.mark.parametrize(
    ("module", "message"),
    [(None, "uv sync --group eam"), (ModuleType("rgpot"), "has no EAMAlPot")],
)
def test_harness_run_without_the_kernel_keeps_the_work_directory(monkeypatch, tmp_path, module, message):
    monkeypatch.setitem(sys.modules, "rgpot", module)
    potentials.eam_al_kernel.cache_clear()
    kept = tmp_path / "work" / "states"
    kept.mkdir(parents=True)
    with pytest.raises(ImportError, match=message):
        htst_eon.run_htst(
            ROOT,
            "eon-svn-r2549/htst-al-dimer",
            tmp_path / "eonclient",
            tmp_path / "benchmark.dat",
            tmp_path / "work",
            1,
        )
    assert kept.is_dir()


@pytest.fixture
def after_uncounted_run(monkeypatch, tmp_path):
    """Arguments of run_htst after a ``harness=False`` run on a client with its own rgpot."""
    environment = tmp_path / "environment"
    site = tmp_path / "client" / "lib" / "python3.12" / "site-packages"
    for folder, name in ((environment, "environment"), (site, "client")):
        folder.mkdir(parents=True)
        (folder / "rgpot.py").write_text(f"def EAMAlPot():\n    return {name!r}\n", encoding="utf-8")
    for key in ("PATH", "PYTHONPATH", "LD_LIBRARY_PATH"):
        monkeypatch.setenv(key, os.environ.get(key, ""))
    monkeypatch.setattr(sys, "path", [str(environment), *sys.path])
    monkeypatch.setitem(sys.modules, "eon", None)
    monkeypatch.setitem(sys.modules, "rgpot", None)
    del sys.modules["rgpot"]
    potentials.eam_al_kernel.cache_clear()
    args = (ROOT, "eon-svn-r2549/htst-al-dimer", tmp_path / "client" / "bin" / "eonclient")
    args += (tmp_path / "benchmark.dat", tmp_path / "work", 1)
    with pytest.raises(ImportError, match="eon"):
        htst_eon.run_htst(*args, harness=False)
    assert "rgpot" not in sys.modules
    assert str(site.resolve()) in sys.path
    yield args
    potentials.eam_al_kernel.cache_clear()


def test_counted_run_ignores_an_earlier_clients_rgpot(after_uncounted_run, monkeypatch):
    class Started(Exception):
        pass

    def start(_kernel):
        raise Started

    monkeypatch.setattr(htst_eon, "PotServer", start)
    prepared = list(sys.path)
    with pytest.raises(Started):
        htst_eon.run_htst(*after_uncounted_run)
    assert potentials.eam_al_kernel() == "environment"
    assert sys.path == prepared


def test_counted_run_refuses_an_rgpot_loaded_from_the_client(after_uncounted_run):
    assert potentials.eam_al_kernel() == "client"
    kept = after_uncounted_run[4] / "states"
    kept.mkdir()
    prepared = list(sys.path)
    with pytest.raises(ImportError, match="loaded from an eOn install"):
        htst_eon.run_htst(*after_uncounted_run)
    assert kept.is_dir()
    assert sys.path == prepared


def test_eam_al_gradient_matches_finite_differences():
    pytest.importorskip("rgpot")
    rng = np.random.default_rng(2)
    pos = np.array([[0.0, 0.0, 0.0], [2.6, 0.1, -0.2], [1.2, 2.4, 0.3]])
    pos += rng.normal(scale=0.02, size=pos.shape)
    box = np.array([20.0, 20.0, 20.0])
    x = pos.reshape(-1)

    def energy(point):
        value, _gradient = eam_al(point.reshape(-1, 3), box)
        return value

    _value, gradient = eam_al(pos, box)
    step = 1e-6
    finite = np.zeros_like(x)
    for index in range(x.size):
        plus = x.copy()
        minus = x.copy()
        plus[index] += step
        minus[index] -= step
        finite[index] = (energy(plus) - energy(minus)) / (2.0 * step)
    assert gradient == pytest.approx(finite, rel=1e-4, abs=1e-5)


def test_eam_al_drops_pairs_past_the_truncation_radius():
    pytest.importorskip("rgpot")
    box = np.array([30.0, 30.0, 30.0])
    far = np.array([[0.0, 0.0, 0.0], [8.0, 0.0, 0.0]])
    energy, gradient = eam_al(far, box)
    assert energy == pytest.approx(0.0, abs=1e-12)
    assert np.linalg.norm(gradient) == pytest.approx(0.0, abs=1e-12)


def test_pt_problem_names_morse_pt():
    problem = load_problem(ROOT / "problems" / "hTST" / "Pt.toml")
    assert problem["potential"]["evaluator"] == "morse_pt"
    assert problem["potential"]["cutoff"] == 9.5
    box = np.array([30.0, 30.0, 30.0])
    inside, _gradient = morse_pt(np.array([[0.0, 0.0, 0.0], [8.0, 0.0, 0.0]]), box)
    outside, gradient = morse_pt(np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]), box)
    assert inside != 0.0
    assert outside == pytest.approx(0.0, abs=1e-12)
    assert np.linalg.norm(gradient) == pytest.approx(0.0, abs=1e-12)
