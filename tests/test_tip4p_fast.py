import math
import shutil

import numpy as np
import pytest

from optbench import tip4p_fast
from optbench.board import _failure_text
from optbench.ccd import tip4p_minimum
from optbench.globalopt import judge_globalopt
from optbench.runners.anneal_go import SearchStop, bind_potential
from optbench.score import score_v2
from optbench.tip4p import rigid_from_ohh, tip4p


@pytest.fixture
def fresh_kernel(monkeypatch, tmp_path):
    monkeypatch.setenv("OPTBENCH_FASTPOT_DIR", str(tmp_path))
    monkeypatch.delenv("OPTBENCH_TIP4P_FAST", raising=False)
    monkeypatch.setattr(tip4p_fast, "_LIB", None)
    monkeypatch.setattr(tip4p_fast, "_AGREES", None)
    return tip4p_fast


def _geometries() -> list[np.ndarray]:
    rng = np.random.default_rng(7)
    rows = [rigid_from_ohh(tip4p_minimum(size)["positions"]).reshape(-1) for size in (10, 15, 20)]
    for count in (1, 2, 3, 8, 20, 64):
        for scale in (1e-10, 0.3, 2.5):
            coords = rng.normal(scale=1.5 * count ** (1 / 3) + 2.0, size=(count, 6))
            coords[:, 3:] = rng.normal(scale=scale, size=(count, 3))
            rows.append(coords.reshape(-1))
    walk = rows[2].copy()
    for _step in range(10):
        walk = walk + rng.normal(scale=0.02, size=walk.size)
        rows.append(walk.copy())
    return rows


@pytest.mark.skipif(shutil.which("gcc") is None, reason="needs gcc")
def test_native_kernel_matches_the_python_potential_bit_for_bit(fresh_kernel):
    loaded = fresh_kernel.library()
    assert loaded is not None
    for coords in _geometries():
        energy, gradient = tip4p(coords)
        native_energy, native_gradient = fresh_kernel._call(loaded, coords)
        assert native_energy == energy
        assert np.array_equal(native_gradient, np.asarray(gradient).reshape(-1))
    assert fresh_kernel.agrees()
    assert fresh_kernel.record_fields()["evaluator"] == "tip4p_fast"
    coords = _geometries()[2]
    assert fresh_kernel.evaluate(coords)[0] == tip4p(coords)[0]


def test_python_potential_is_kept_when_the_kernel_is_off_or_missing(fresh_kernel, monkeypatch, tmp_path):
    coords = _geometries()[0]
    expected_energy, expected_gradient = tip4p(coords)
    monkeypatch.setenv("OPTBENCH_TIP4P_FAST", "0")
    assert fresh_kernel.library() is None
    assert not fresh_kernel.agrees()
    assert fresh_kernel.record_fields()["evaluator"] == "python"
    energy, gradient = fresh_kernel.evaluate(coords)
    assert energy == expected_energy
    assert np.array_equal(np.asarray(gradient), np.asarray(expected_gradient))

    monkeypatch.delenv("OPTBENCH_TIP4P_FAST")
    monkeypatch.setattr(fresh_kernel, "_SOURCE", tmp_path / "absent.c")
    assert fresh_kernel.library() is None
    assert fresh_kernel.record_fields() == {"numpy": np.__version__, "kernel_sha256": "", "evaluator": "python"}
    assert fresh_kernel.evaluate(coords)[0] == expected_energy


def test_a_wall_stop_under_the_cap_is_the_wall_class():
    reference = -872.9887544952
    tolerance = 0.001
    cap = 100
    judged = judge_globalopt(reference + 5.0, 40, reference=reference, tolerance=tolerance, cap=cap, wall=True)
    assert judged["success"] is False
    assert judged["failure"] == "wall"
    assert judged["reasons"] == ["wall"]
    hit = judge_globalopt(reference, 40, reference=reference, tolerance=tolerance, cap=cap, wall=True)
    assert hit["success"] is True
    capped = judge_globalopt(reference + 5.0, cap, reference=reference, tolerance=tolerance, cap=cap, wall=True)
    assert capped["failure"] == "cap"
    blown = judge_globalopt(math.nan, 40, reference=reference, tolerance=tolerance, cap=cap, wall=True)
    assert blown["failure"] == "divergence"
    plain = judge_globalopt(reference + 5.0, 40, reference=reference, tolerance=tolerance, cap=cap)
    assert plain["failure"] == "wrong_stationary"


def test_bind_potential_raises_at_the_wall_only_when_one_is_set():
    def bowl(values):
        flat = np.asarray(values, dtype=np.float64)
        return float(np.dot(flat, flat)), 2.0 * flat

    _potential, state, objective, _gradient = bind_potential(bowl, cap=10, target=-1.0, wall_s=0.0)
    with pytest.raises(SearchStop):
        objective(np.ones(3))
    assert state["wall_hit"] is True
    assert state["cap_hit"] is False

    _potential, state, objective, _gradient = bind_potential(bowl, cap=10, target=-1.0)
    assert objective(np.ones(3)) == 3.0
    assert state["wall_hit"] is False


def test_n_wall_is_emitted_only_when_a_start_hit_the_wall():
    cap = 50
    records = [
        judge_globalopt(-10.0, 4, reference=-10.0, tolerance=0.001, cap=cap),
        judge_globalopt(-9.0, 8, reference=-10.0, tolerance=0.001, cap=cap, wall=True),
    ]
    for record in records:
        record.update(schema="optbench.start/v2", counter="harness", comparable=True)
    summary = score_v2(records, cap)
    assert summary["n_wall"] == 1
    assert summary["nfailed"] == 1
    assert summary["par2_mean"] == pytest.approx((4 + 2 * cap) / 2)
    assert "n_wall" not in score_v2(records[:1], cap)


def test_failure_text_shows_wall_only_when_counted():
    quiet = {"crash": 0, "divergence": 0, "cap": 0, "wrong_stationary": 1}
    assert _failure_text(quiet) == "crash 0, divergence 0, cap 0, wrong_stationary 1"
    assert _failure_text({**quiet, "wall": 0}) == "crash 0, divergence 0, cap 0, wrong_stationary 1"
    assert _failure_text({**quiet, "wall": 3}).endswith("wrong_stationary 1, wall 3")
