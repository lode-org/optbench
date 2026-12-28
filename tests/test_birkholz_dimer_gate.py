"""Independent harness for a failed Birkholz dimer and its certificate.

The cases call ``run_gpridge`` with a stand-in gprd. They do not reuse the
other h2h arm tests. Exit 0 and exit 2 stay scoreable. Any other gprd
status, and a parent timeout, keep the oracle calls already spent and do
not adopt the midpoint. The native certificate joins validation_calls and
stays out of force_calls. The stand-in handoff parses no oracle counts. A
band or dimer cut before its oracle summary keeps the flushed progress
count, and the failed row calls it a lower bound. A Baker band follows the
same rule.
"""

from __future__ import annotations

import ast
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.calculators.calculator import Calculator, all_changes

from molecular_fixture import RadialSaddle, needs
from optbench.engines.molecular.gpridge_arm import native_certificate_calls, run_gpridge


class _Packaged(RadialSaddle):
    def __init__(self):
        super().__init__()
        self.package = "model.pt2"
        self.box = 30.0


def _pair():
    reactant = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]])
    product = Atoms("H2", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
    return reactant, product


def _native():
    from ase.io import read, write

    class Native:
        def band_peak(self, band, template, destination):
            del template
            text = (Path(band) / "gprn.log").read_text()
            if "Max-energy image index:" not in text:
                raise RuntimeError("band log has no interior maximum")
            frames = read(Path(band) / "band.con", index=":", format="eon")
            destination = Path(destination)
            destination.mkdir(parents=True, exist_ok=True)
            write(destination / "pos.con", frames[1], format="eon")
            (destination / "direction.dat").write_text("1 0 0\n1 0 0\n")
            return 1

        def write_positions(self, template, positions, destination):
            frame = read(template, format="eon")
            frame.set_positions(positions, apply_constraint=False)
            frame.set_pbc(False)
            write(destination, frame, format="eon")

    return Native()


def _band(path: Path) -> None:
    from ase.io import write

    frames = []
    for value in (0.40, 0.74, 1.10):
        frame = Atoms("H2", positions=[[0.0, 0.0, 0.0], [value, 0.0, 0.0]])
        frame.set_cell([30.0, 30.0, 30.0])
        frame.set_pbc(False)
        frames.append(frame)
    write(path, frames, format="eon")


def _dimer_log(bond: float, extra: str = "") -> str:
    return (
        "Oracle calls (dimer total): 7\n"
        f"{extra}"
        "Final midpoint coordinates (2 atoms):\n"
        "0.0 0.0 0.0\n"
        f"{bond:.2f} 0.0 0.0\n"
        "End of final midpoint coordinates\n"
    )


def _arm(tmp_path, monkeypatch, reply, calculator=None, env=None, dimer=True):
    """Run one Birkholz cell. ``reply`` sees the driver names and the cwd."""
    from optbench.engines.molecular import gpridge_arm

    launches = []

    def launch(argv, cwd, env, seconds):
        del env, seconds
        launches.append(list(argv))
        names = [Path(part).name for part in argv]
        if "gprn" in names:
            _band(Path(cwd) / "band.con")
            (Path(cwd) / "obs-archive").mkdir()
            return 0, "Max-energy image index: 1\nOracle calls (to convergence): 4\n", "", False
        return reply(names, Path(cwd))

    monkeypatch.delenv("GPR_UMA_ENGINE", raising=False)
    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    for key, value in (env or {}).items():
        monkeypatch.setenv(key, value)
    monkeypatch.setattr(gpridge_arm, "birkholz_blockers", lambda: "")
    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: tmp_path / "gprn")
    monkeypatch.setattr(gpridge_arm, "locate_gprd", lambda: tmp_path / "gprd" if dimer else None)
    monkeypatch.setattr(gpridge_arm, "run_bounded", launch)
    monkeypatch.setattr(gpridge_arm, "_native_case", _native)
    monkeypatch.setattr(
        gpridge_arm,
        "write_environment_types",
        lambda work, reactant, product: Path(work).joinpath("environment.types.dat").write_text(
            "0 1 0 0\n1 1 0 0\n"
        )
        or Path(work) / "environment.types.dat",
    )
    monkeypatch.setattr(
        gpridge_arm,
        "write_dimer_params",
        lambda dest, reactant: Path(dest).write_bytes(b"params") or Path(dest),
    )
    reactant, product = _pair()
    base = calculator if calculator is not None else _Packaged()
    row = run_gpridge(reactant, product, base, 0, 1, 1, tmp_path / "cell", "birkholz")
    return row, launches


def _bond(path: Path) -> float:
    from ase.io import read

    frame = read(path, format="eon")
    return float(frame.positions[1, 0])


def test_certificate_line_is_the_subtracted_stencil():
    text = (
        "Oracle calls (to convergence): 27  (certificate=4)\n"
        "Oracle calls (with validation): 29  (validation=2)\n"
        "Cartesian validation stencil: calls=19 wall_s=1.5 complete=1\n"
        "Oracle calls (certificate): 3\n"
        "Oracle calls (certificate): 19\n"
    )
    assert native_certificate_calls(text) == 19
    assert native_certificate_calls("Oracle calls (dimer total): 0\n") == 0


def test_exit_0_and_2_stay_scoreable(tmp_path, monkeypatch):
    for code, bond, adopted in ((0, 0.74, 0.74), (2, 0.74, 0.74), (0, 0.40, 0.40)):
        work = tmp_path / f"ok-{code}-{bond}"

        def reply(names, cwd, code=code, bond=bond):
            del names, cwd
            return code, _dimer_log(bond), "", False

        row, launches = _arm(work, monkeypatch, reply)
        assert len(launches) == 2, code
        assert row["force_calls"] == 11, code
        assert row["fmax_eV_A"] is not None, code
        assert f"gprd return code {code}" in row["stop_reason"]
        assert abs(_bond(work / "cell" / "saddle" / "pos.con") - adopted) < 1e-6
        assert "GPRidge wall" not in row["stop_reason"]
    accepted = _arm(
        tmp_path / "saddle",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
    )[0]
    assert accepted["accepted"] is True
    assert accepted["optimizer_stopped"] is True
    assert accepted["fmax_eV_A"] == 0.0


def test_unfinished_dimer_keeps_spent_calls_and_drops_the_midpoint(tmp_path, monkeypatch):
    cases = ((1, False), (3, False), (139, False), (-9, False), (None, True))
    for code, timed_out in cases:
        work = tmp_path / f"bad-{code}-{int(timed_out)}"

        def reply(names, cwd, code=code, timed_out=timed_out):
            del names, cwd
            extra = "Oracle calls (certificate): 19\n"
            return code, _dimer_log(0.40, extra), "", timed_out

        row, launches = _arm(work, monkeypatch, reply)
        assert len(launches) == 2, (code, timed_out)
        assert row["accepted"] is False
        assert row["optimizer_stopped"] is False
        assert row["fmax_eV_A"] is None
        assert row["n_imaginary"] is None
        assert row["force_calls"] == 11
        assert row["validation_calls"] == 19
        assert abs(_bond(work / "cell" / "saddle" / "pos.con") - 0.74) < 1e-6
        if timed_out:
            assert "wall ended during the Birkholz dimer" in row["stop_reason"]
        else:
            assert f"gprd return {code} is not a finished Birkholz dimer" in row["stop_reason"]


def test_exit_1_at_the_analytical_saddle_is_not_accepted(tmp_path, monkeypatch):
    row, _launches = _arm(
        tmp_path,
        monkeypatch,
        lambda names, cwd: (1, _dimer_log(0.74, "Oracle calls (certificate): 19\n"), "", False),
    )
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 11
    assert row["validation_calls"] == 19
    assert "gprd return 1 is not a finished Birkholz dimer" in row["stop_reason"]


def test_a_finished_dimer_without_a_report_keeps_the_band_calls(tmp_path, monkeypatch):
    def reply(names, cwd):
        del names, cwd
        return 0, "Converged: yes\n", "", False

    row, _launches = _arm(tmp_path, monkeypatch, reply)
    assert row["accepted"] is False
    assert row["force_calls"] == 4
    assert row["fmax_eV_A"] is None
    assert "did not report oracle calls" in row["stop_reason"]


def test_certificate_joins_validation_calls_and_not_force_calls(tmp_path, monkeypatch):
    plain, _plain_argv = _arm(
        tmp_path / "plain",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
    )
    marked, _marked_argv = _arm(
        tmp_path / "marked",
        monkeypatch,
        lambda names, cwd: (
            0,
            _dimer_log(
                0.74,
                "Oracle calls (with validation): 29  (validation=2)\n"
                "Cartesian validation stencil: calls=19 wall_s=1.5 complete=1\n"
                "Oracle calls (certificate): 19\n",
            ),
            "",
            False,
        ),
    )
    assert plain["force_calls"] == 11
    assert marked["force_calls"] == 11
    assert marked["validation_calls"] == plain["validation_calls"] + 19
    assert marked["accepted"] is True
    assert marked["wall_s"] is not None


def test_named_engine_is_passed_to_both_stages(tmp_path, monkeypatch):
    engine = tmp_path / "libuma_engine.so"
    engine.write_bytes(b"")
    _row, launches = _arm(
        tmp_path / "run",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
        env={"GPR_UMA_ENGINE": str(engine)},
    )
    folder = str(tmp_path.resolve())
    for argv in launches:
        assert argv[argv.index("--engine-dir") + 1] == folder


def test_both_drivers_start_without_the_mpirun_on_path(tmp_path, monkeypatch):
    mpirun = tmp_path / "mpirun"
    mpirun.write_text("#!/bin/sh\nexit 0\n")
    mpirun.chmod(0o755)
    _row, launches = _arm(
        tmp_path,
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
        env={"PATH": str(tmp_path)},
    )
    assert [argv[0] for argv in launches] == [str(tmp_path / "gprn"), str(tmp_path / "gprd")]


def test_a_real_driver_without_an_engine_does_not_start(tmp_path, monkeypatch):
    root = tmp_path / "run"
    root.mkdir()
    for name in ("gprn", "gprd"):
        path = root / name
        path.write_text("#!/bin/sh\nexit 0\n")
        path.chmod(0o755)
    row, launches = _arm(
        root,
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
    )
    assert launches == []
    assert row["accepted"] is False
    assert row["force_calls"] is None
    assert "libuma_engine.so was not found" in row["stop_reason"]


def test_a_stub_driver_still_omits_a_missing_engine_dir(tmp_path, monkeypatch):
    _row, launches = _arm(
        tmp_path,
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
    )
    assert len(launches) == 2
    assert all("--engine-dir" not in argv for argv in launches)


def test_help_failure_does_not_drop_the_dimer_flags(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    root = tmp_path / "run"
    root.mkdir()
    engine = tmp_path / "libuma_engine.so"
    engine.write_bytes(b"")
    for name in ("gprn", "gprd"):
        path = root / name
        path.write_text("#!/bin/sh\nexit 0\n")
        path.chmod(0o755)

    def explode(*args, **kwargs):
        del args, kwargs
        raise subprocess.TimeoutExpired(cmd="gprd --help", timeout=30)

    monkeypatch.setattr(gpridge_arm.subprocess, "run", explode)
    row, launches = _arm(
        root,
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
        env={"GPR_UMA_ENGINE": str(engine)},
    )
    assert len(launches) == 1
    names = [Path(part).name for part in launches[0]]
    assert "gprn" in names
    assert "gprd" not in names
    assert row["accepted"] is False
    assert row["force_calls"] == 4
    assert "gprd --help failed" in row["stop_reason"]
    assert not (root / "cell" / "saddle" / "gprd.log").exists()


def test_help_on_a_missing_binary_stays_empty_and_a_failed_help_raises(tmp_path, monkeypatch):
    from optbench.engines.molecular.gpridge_arm import _gprd_capabilities

    assert _gprd_capabilities(tmp_path / "absent-gprd") == {}
    binary = tmp_path / "gprd"
    binary.write_text("#!/bin/sh\nexit 3\n")
    binary.chmod(0o755)
    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    try:
        _gprd_capabilities(binary)
    except RuntimeError as exc:
        assert "returned 3" in str(exc)
    else:
        raise AssertionError("a failing gprd --help was treated as no flags")


def test_capabilities_are_read_once_and_reused(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    calls = {"n": 0}

    def counted(binary):
        del binary
        calls["n"] += 1
        return {"dimer_energy_floor": False, "oracle_stencil": True}

    monkeypatch.setattr(gpridge_arm, "_gprd_capabilities", counted)
    _row, launches = _arm(
        tmp_path,
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
    )
    dimer = launches[1]
    assert calls["n"] == 1
    assert "--oracle-stencil" in dimer
    assert "--dimer-energy-floor" not in dimer


def test_endpoints_keep_cartesian_positions(tmp_path):
    from ase.io import read

    from optbench.engines.molecular.gpridge_arm import _write_endpoints

    reactant = Atoms("H2", positions=[[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]], cell=[5.0, 5.0, 5.0])
    product = Atoms("H2", positions=[[1.5, 2.5, 3.5], [4.5, 5.5, 6.5]], cell=[5.0, 5.0, 5.0])
    reactant_path, product_path = _write_endpoints(reactant, product, tmp_path, 30.0)
    written = read(reactant_path, format="eon")
    assert np.allclose(written.positions, reactant.positions)
    assert np.allclose(written.cell.lengths(), [30.0, 30.0, 30.0])
    assert not written.pbc.any()
    other = read(product_path, format="eon")
    assert np.allclose(other.positions, product.positions)


def test_every_ase_call_names_its_options():
    from optbench.engines.molecular import gpridge_arm

    calls = [
        node
        for node in ast.walk(ast.parse(Path(gpridge_arm.__file__).read_text(encoding="utf-8")))
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id in {"read", "write"}
    ]
    assert {call.func.id for call in calls} == {"read", "write"}
    for call in calls:
        options = {option.arg: ast.unparse(option.value) for option in call.keywords}
        assert options["format"] == "'eon'", call.lineno
        assert options["parallel"] == "False", call.lineno
        if call.func.id == "write":
            assert options["append"] == "False", call.lineno
        else:
            assert "index" in options, call.lineno


def test_interop_threads_are_set_before_the_product(monkeypatch):
    from optbench.engines.molecular import protocol

    order = []

    class Torch:
        def get_num_interop_threads(self):
            return 8

        def set_num_interop_threads(self, count):
            order.append(("interop", count))

        def set_num_threads(self, count):
            order.append(("intra", count))

        def mm(self, left, right):
            del right
            order.append("product")
            return left

        def ones(self, *shape):
            return shape

    monkeypatch.setitem(sys.modules, "torch", Torch())
    monkeypatch.setattr(protocol, "_limit_loaded_blas", lambda count: order.append(("blas", count)))
    protocol.pin_one_thread()
    assert order == [("interop", 1), "product", ("intra", 1), ("blas", 1)]


def test_an_initialized_interop_pool_does_not_crash(monkeypatch):
    from optbench.engines.molecular import protocol

    seen = []

    class Torch:
        def get_num_interop_threads(self):
            return 4

        def set_num_interop_threads(self, count):
            del count
            raise RuntimeError("interop threads already initialized")

        def set_num_threads(self, count):
            seen.append(count)

        def mm(self, left, right):
            del right
            seen.append("product")
            return left

        def ones(self, *shape):
            return shape

    monkeypatch.setitem(sys.modules, "torch", Torch())
    monkeypatch.setattr(protocol, "_limit_loaded_blas", lambda count: None)
    protocol.pin_one_thread()
    assert seen == ["product", 1]


def test_baker_band_exit_is_left_alone(tmp_path, monkeypatch):
    """Baker's gprn exit gate predates this fix and stays a follow-up."""
    from optbench.engines.molecular import gpridge_arm

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        _band(Path(cwd) / "band.con")
        return 1, "Oracle calls (to convergence): 4\n", "", False

    monkeypatch.delenv("GPR_UMA_ENGINE", raising=False)
    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: tmp_path / "gprn")
    monkeypatch.setattr(gpridge_arm, "run_bounded", launch)
    reactant, product = _pair()
    row = run_gpridge(reactant, product, _Packaged(), 0, 1, 1, tmp_path / "cell", "baker")
    assert row["force_calls"] == 4
    assert row["fmax_eV_A"] is not None
    assert "gprn return code 1" in row["stop_reason"]
    assert not (tmp_path / "cell" / "saddle").exists()


def test_gpr_uma_engine_must_name_the_shared_library(tmp_path, monkeypatch):
    (tmp_path / "engine.txt").write_text("nope")
    row, launches = _arm(
        tmp_path / "run",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
        env={"GPR_UMA_ENGINE": str(tmp_path / "engine.txt")},
    )
    assert launches == []
    assert row["accepted"] is False
    assert "is not libuma_engine.so" in row["stop_reason"]


def test_requirements_pin_the_birkholz_handoff_imports():
    text = (Path(__file__).resolve().parents[1] / "environments" / "molecular-requirements.txt").read_text()
    for pin in ("pycapnp==2.2.4", "readcon-chemfiles==0.26.1", "featomic==0.6.7"):
        assert pin in text
    assert "gpridge_arm parses a gprn CON spec v4 frame with its own reader." in text


def test_a_missing_dimer_driver_keeps_the_band_calls(tmp_path, monkeypatch):
    row, launches = _arm(
        tmp_path / "run",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
        dimer=False,
    )
    assert len(launches) == 1
    assert row["accepted"] is False
    assert row["force_calls"] == 4
    assert "gprd was not found" in row["stop_reason"]


def _gprn_cell(tmp_path, monkeypatch, launch, panel="birkholz"):
    from optbench.engines.molecular import gpridge_arm

    seen = {"gprd": 0}

    def locate_dimer():
        seen["gprd"] += 1
        return tmp_path / "gprd"

    monkeypatch.delenv("GPR_UMA_ENGINE", raising=False)
    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    monkeypatch.setattr(gpridge_arm, "birkholz_blockers", lambda: "")
    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: tmp_path / "gprn")
    monkeypatch.setattr(gpridge_arm, "locate_gprd", locate_dimer)
    monkeypatch.setattr(gpridge_arm, "run_bounded", launch)
    monkeypatch.setattr(
        gpridge_arm,
        "write_environment_types",
        lambda work, reactant, product: Path(work).joinpath("environment.types.dat").write_text(
            "0 1 0 0\n"
        )
        or Path(work) / "environment.types.dat",
    )
    reactant, product = _pair()
    row = run_gpridge(reactant, product, _Packaged(), 0, 1, 1, tmp_path / "cell", panel)
    return row, seen


def _refuse_writes(monkeypatch, names: set[str], message: str, error=OSError) -> None:
    original = Path.write_text

    def guarded(self, data, *args, **kwargs):
        if self.name in names:
            raise error(message)
        return original(self, data, *args, **kwargs)

    monkeypatch.setattr(Path, "write_text", guarded)


def test_a_band_without_band_con_keeps_the_band_calls(tmp_path, monkeypatch):
    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        return 1, "Oracle calls (to convergence): 4\n", "", False

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["n_imaginary"] is None
    assert row["force_calls"] == 4
    assert row["validation_calls"] == 0
    assert "gprn wrote no band.con" in row["stop_reason"]
    assert seen["gprd"] == 0
    assert "Oracle calls (to convergence): 4" in (tmp_path / "cell" / "gprn.out").read_text()


@pytest.mark.parametrize("error", [OSError, RuntimeError])
def test_a_failed_band_log_keeps_the_band_calls(tmp_path, monkeypatch, error):
    _refuse_writes(monkeypatch, {"gprn.out", "gprn.err"}, "band log write failed", error)

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        _band(Path(cwd) / "band.con")
        return 0, "Oracle calls (to convergence): 4\n", "", False

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert row["validation_calls"] == 0
    assert "band log write failed" in row["stop_reason"]
    assert seen["gprd"] == 0


def test_a_band_timeout_without_band_con_keeps_the_band_calls(tmp_path, monkeypatch):
    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        return None, "Oracle calls (to convergence): 4\n", "", True

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert row["validation_calls"] == 0
    assert "wall ended before the Birkholz dimer" in row["stop_reason"]
    assert seen["gprd"] == 0
    assert not (tmp_path / "cell" / "saddle").exists()


def test_baker_missing_band_con_keeps_the_band_calls(tmp_path, monkeypatch):
    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        time.sleep(0.05)
        return 1, "Oracle calls (to convergence): 4\n", "", False

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert row["wall_s"] >= 0.05
    assert "gprn wrote no band.con" in row["stop_reason"]
    assert "lower bound" not in row["stop_reason"]
    assert seen["gprd"] == 0


def test_a_failed_baker_band_keeps_its_calls_and_its_wall(tmp_path, monkeypatch):
    def no_band(cwd):
        del cwd

    def torn_band(cwd):
        (cwd / "band.con").write_text("torn\n")

    cases = (
        ("missing", no_band, set(), "gprn wrote no band.con"),
        ("torn", torn_band, set(), ""),
        ("log", lambda cwd: _band(cwd / "band.con"), {"gprn.out"}, "band log write failed"),
    )
    for name, leave, refused, reason in cases:

        def launch(argv, cwd, env, seconds, leave=leave):
            del argv, env, seconds
            time.sleep(0.05)
            leave(Path(cwd))
            return 1, "Oracle calls (to convergence): 4\n", "", False

        with monkeypatch.context() as patch:
            _refuse_writes(patch, refused, "band log write failed")
            row, seen = _gprn_cell(tmp_path / name, patch, launch, panel="baker")
        assert row["accepted"] is False, name
        assert row["optimizer_stopped"] is False, name
        assert row["fmax_eV_A"] is None, name
        assert row["force_calls"] == 4, name
        assert row["validation_calls"] == 0, name
        assert 0.05 <= row["wall_s"] < 5.0, name
        assert reason in row["stop_reason"], name
        assert seen["gprd"] == 0, name


def test_a_raised_index_check_keeps_the_dimer_calls_and_its_certificate(tmp_path, monkeypatch):
    class Displaced(_Packaged):
        """The index check moves an atom off the bond axis. The search does not."""

        def calculate(self, atoms=None, properties=("energy",), system_changes=None):
            if atoms.positions[0, 1] != 0.0:
                raise RuntimeError("no force")
            super().calculate(atoms, properties, system_changes)

    def reply(names, cwd):
        del names, cwd
        return 0, _dimer_log(0.74, "Oracle calls (certificate): 19\n"), "", False

    row, launches = _arm(tmp_path / "run", monkeypatch, reply, calculator=Displaced())
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["force_calls"] == 11
    assert row["validation_calls"] == 19
    assert row["wall_s"] is not None
    assert "no force" in row["stop_reason"]




def _baker_band(text, code=0, timed_out=False):
    """A stand-in Baker gprn that takes 0.05 s and writes band.con."""

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        time.sleep(0.05)
        _band(Path(cwd) / "band.con")
        return code, text, "", timed_out

    return launch


@pytest.mark.parametrize(("code", "timed_out"), [(0, False), (None, True)])
def test_a_baker_progress_count_is_not_accepted(tmp_path, monkeypatch, code, timed_out):
    launch = _baker_band(_BAND_PROGRESS, code, timed_out)
    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 17
    assert row["wall_s"] >= 0.05
    assert f"gprn return {code} timed_out={timed_out}" in row["stop_reason"]
    assert "gprn oracle count is a lower bound" in row["stop_reason"]
    assert (tmp_path / "cell" / "gprn.out").read_text() == _BAND_PROGRESS


def test_a_gprd_total_does_not_finish_a_baker_band(tmp_path, monkeypatch):
    launch = _baker_band(_BAND_PROGRESS + "Oracle calls (dimer total): 5\n")
    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is False
    assert row["force_calls"] == 17
    assert "gprn oracle count is a lower bound" in row["stop_reason"]


@pytest.mark.parametrize(("code", "timed_out"), [(0, False), (None, True)])
def test_a_baker_band_with_its_summary_is_scored(tmp_path, monkeypatch, code, timed_out):
    text = _BAND_PROGRESS + "Oracle calls (to convergence): 4\n"
    launch = _baker_band(text, code, timed_out)
    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is True
    assert row["fmax_eV_A"] == 0.0
    assert row["force_calls"] == 4
    assert "lower bound" not in row["stop_reason"]


def test_a_baker_band_with_no_oracle_line_keeps_the_wall(tmp_path, monkeypatch):
    launch = _baker_band("[gprn] startup\n")
    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is False
    assert row["force_calls"] is None
    assert row["wall_s"] >= 0.05
    assert "printed no Oracle calls (to convergence)" in row["stop_reason"]
    assert "lower bound" not in row["stop_reason"]


@pytest.mark.parametrize("error", [OSError, RuntimeError])
def test_a_failed_baker_log_keeps_the_band_calls(tmp_path, monkeypatch, error):
    _refuse_writes(monkeypatch, {"gprn.out", "gprn.err"}, "band log write failed", error)
    cases = (("Oracle calls (to convergence): 4\n", 4, False), (_BAND_PROGRESS, 17, True))
    for text, count, bound in cases:
        launch = _baker_band(text)
        row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
        assert row["accepted"] is False
        assert row["fmax_eV_A"] is None
        assert row["force_calls"] == count
        assert row["wall_s"] >= 0.05
        assert "band log write failed" in row["stop_reason"]
        assert ("gprn oracle count is a lower bound" in row["stop_reason"]) is bound


@pytest.mark.parametrize("stage", ["optbench.engines.molecular.gpridge_arm._score_con", "optbench.engines.molecular.arms.index_one_report"])
def test_a_baker_scoring_error_keeps_the_band_calls(tmp_path, monkeypatch, stage):
    def broken(*args):
        del args
        raise RuntimeError("scoring failed")

    monkeypatch.setattr(stage, broken)
    launch = _baker_band("Oracle calls (to convergence): 4\n")
    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert row["wall_s"] >= 0.05
    assert "scoring failed" in row["stop_reason"]


@pytest.mark.parametrize("error", [OSError, RuntimeError])
def test_a_dimer_launch_error_keeps_the_band_calls(tmp_path, monkeypatch, error):
    def reply(names, cwd):
        del names, cwd
        raise error("gprd failed to exec")

    row, launches = _arm(tmp_path / "run", monkeypatch, reply)
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert row["validation_calls"] == 0
    assert "gprd failed to exec" in row["stop_reason"]
    assert not (tmp_path / "run" / "cell" / "saddle" / "gprd.log").exists()


@pytest.mark.parametrize("error", [OSError, RuntimeError])
def test_a_failed_gprd_log_keeps_a_parsed_dimer_total(tmp_path, monkeypatch, error):
    logs = {"gprd.log", "gprd.out", "gprd.err"}
    _refuse_writes(monkeypatch, logs, "gprd log write failed", error)

    def reply(names, cwd):
        del names, cwd
        return 0, _dimer_log(0.40, "Oracle calls (certificate): 19\n"), "", False

    row, launches = _arm(tmp_path / "run", monkeypatch, reply)
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 11
    assert row["validation_calls"] == 19
    assert "gprd log write failed" in row["stop_reason"]
    assert abs(_bond(tmp_path / "run" / "cell" / "saddle" / "pos.con") - 0.74) < 1e-6


@pytest.mark.parametrize("error", [OSError, RuntimeError])
def test_a_failed_gprd_log_without_a_total_keeps_the_band_calls(tmp_path, monkeypatch, error):
    logs = {"gprd.log", "gprd.out", "gprd.err"}
    _refuse_writes(monkeypatch, logs, "gprd log write failed", error)

    def reply(names, cwd):
        del names, cwd
        return 0, "Converged: yes\n", "", False

    row, launches = _arm(tmp_path / "run", monkeypatch, reply)
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["force_calls"] == 4
    assert row["validation_calls"] == 0
    assert "gprd log write failed" in row["stop_reason"]


_BAND_PROGRESS = "[gp_oie] outer=3 inner=2 ci=1 oracle_calls=17 exit=step\n"
_DIMER_PROGRESS = "Outer relaxation iteration: 2 (oracle_calls=5) pt_obj=0.1\n"
_MIDPOINT_ONLY = (
    "Final midpoint coordinates (2 atoms):\n"
    "0.0 0.0 0.0\n"
    "0.40 0.0 0.0\n"
    "End of final midpoint coordinates\n"
)


def test_a_flushed_band_count_survives_the_wall(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        time.sleep(0.05)
        return None, _BAND_PROGRESS, "", True

    monkeypatch.setattr(gpridge_arm, "_native_case", _native)
    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 17
    assert row["validation_calls"] == 0
    assert row["wall_s"] >= 0.05
    assert "wall ended before the Birkholz dimer" in row["stop_reason"]
    assert "gprn oracle count is a lower bound" in row["stop_reason"]
    assert seen["gprd"] == 0
    assert not (tmp_path / "cell" / "saddle").exists()


def test_a_band_with_no_oracle_line_keeps_the_wall(tmp_path, monkeypatch):
    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        return None, "[gprn] startup\n", "", True

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["force_calls"] is None
    assert row["wall_s"] is not None
    assert "wall ended before the Birkholz dimer" in row["stop_reason"]
    assert "lower bound" not in row["stop_reason"]
    assert seen["gprd"] == 0


@pytest.mark.parametrize("error", [OSError, RuntimeError])
def test_a_failed_band_log_without_calls_keeps_the_error(tmp_path, monkeypatch, error):
    _refuse_writes(monkeypatch, {"gprn.out", "gprn.err"}, "band log write failed", error)

    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        return 1, "[gprn] startup\n", "", False

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["force_calls"] is None
    assert row["wall_s"] is not None
    assert "band log write failed" in row["stop_reason"]
    assert seen["gprd"] == 0


def test_a_band_without_its_summary_does_not_seed_the_dimer(tmp_path, monkeypatch):
    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        _band(Path(cwd) / "band.con")
        return 0, _BAND_PROGRESS, "", False

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 17
    assert row["wall_s"] is not None
    assert "printed no Oracle calls (to convergence)" in row["stop_reason"]
    assert "gprn oracle count is a lower bound" in row["stop_reason"]
    assert seen["gprd"] == 0


def test_a_dimer_cut_before_its_total_keeps_a_lower_bound(tmp_path, monkeypatch):
    cases = (
        (None, True, "wall ended during the Birkholz dimer"),
        (1, False, "gprd return 1 is not a finished Birkholz dimer"),
        (0, False, "gprd return 0 printed no Oracle calls (dimer total)"),
    )
    for code, timed_out, reason in cases:
        work = tmp_path / f"cut-{code}"

        def reply(names, cwd, code=code, timed_out=timed_out):
            del names, cwd
            return code, _DIMER_PROGRESS + _MIDPOINT_ONLY, "", timed_out

        row, launches = _arm(work, monkeypatch, reply)
        assert len(launches) == 2, code
        assert row["accepted"] is False
        assert row["fmax_eV_A"] is None
        assert row["force_calls"] == 9
        assert row["wall_s"] is not None
        assert reason in row["stop_reason"]
        assert "gprd oracle count is a lower bound" in row["stop_reason"]
        assert abs(_bond(work / "cell" / "saddle" / "pos.con") - 0.74) < 1e-6


def test_a_torn_baker_summary_keeps_the_flushed_count(tmp_path, monkeypatch):
    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        _band(Path(cwd) / "band.con")
        stdout = _BAND_PROGRESS + "Oracle calls (to convergence): 3"
        return 0, stdout, "note", False

    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel="baker")
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 17
    assert "gprn oracle count is a lower bound" in row["stop_reason"]
    assert (tmp_path / "cell" / "gprn.out").read_text().endswith(": 3")
    assert (tmp_path / "cell" / "gprn.err").read_text() == "note"


def test_a_torn_dimer_total_is_not_accepted(tmp_path, monkeypatch):
    stdout = (
        "Outer relaxation iteration: 2 (oracle_calls=120) pt_obj=0.1\n"
        + _MIDPOINT_ONLY
        + "Oracle calls (dimer total): 1"
    )

    def reply(names, cwd):
        del names, cwd
        return 0, stdout, "note", False

    row, launches = _arm(tmp_path, monkeypatch, reply)
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 124
    assert "gprd oracle count is a lower bound" in row["stop_reason"]
    assert "printed no Oracle calls (dimer total)" in row["stop_reason"]
    assert (tmp_path / "cell" / "saddle" / "gprd.out").read_text().endswith(": 1")
    assert abs(_bond(tmp_path / "cell" / "saddle" / "pos.con") - 0.74) < 1e-6


def test_a_torn_certificate_is_not_added(tmp_path, monkeypatch):
    plain, _plain = _arm(
        tmp_path / "plain",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74), "", False),
    )
    torn = _dimer_log(0.74) + "Oracle calls (certificate): 1"
    row, _launches = _arm(
        tmp_path / "torn",
        monkeypatch,
        lambda names, cwd: (0, torn, "note", False),
    )
    assert row["accepted"] is True
    assert row["force_calls"] == 11
    assert row["validation_calls"] == plain["validation_calls"]
    assert (tmp_path / "torn" / "cell" / "saddle" / "gprd.out").read_text().endswith(": 1")


def test_only_a_stencil_dimer_needs_the_driver_total(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    log = (
        "Final convergence obtained after 2 relaxation phases "
        "(total number of image evaluations: 6). Returning the measured geometry.\n"
        + _MIDPOINT_ONLY
    )
    plain, _launches = _arm(tmp_path / "plain", monkeypatch, lambda names, cwd: (0, log, "", False))
    monkeypatch.setattr(gpridge_arm, "_gprd_capabilities", lambda binary: {"oracle_stencil": True})
    stencil, launches = _arm(
        tmp_path / "stencil", monkeypatch, lambda names, cwd: (0, log, "", False)
    )
    assert plain["force_calls"] == 10
    assert plain["fmax_eV_A"] is not None
    assert "--oracle-stencil" in launches[1]
    assert stencil["accepted"] is False
    assert stencil["fmax_eV_A"] is None
    assert stencil["force_calls"] == 10
    assert "gprd oracle count is a lower bound" in stencil["stop_reason"]


def test_an_unreadable_midpoint_keeps_the_dimer_calls(tmp_path, monkeypatch):
    log = _dimer_log(0.74, "Oracle calls (certificate): 19\n").replace("0.74", "0.7x")
    row, launches = _arm(tmp_path / "run", monkeypatch, lambda names, cwd: (0, log, "", False))
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["force_calls"] == 11
    assert row["validation_calls"] == 19
    assert "0.7x" in row["stop_reason"]


def test_a_scoring_error_after_the_dimer_keeps_spent_calls(tmp_path, monkeypatch):
    from optbench.engines.molecular import arms

    def broken(atoms):
        del atoms
        raise RuntimeError("hessian failed")

    monkeypatch.setattr(arms, "index_one_report", broken)
    row, launches = _arm(
        tmp_path / "run",
        monkeypatch,
        lambda names, cwd: (0, _dimer_log(0.74, "Oracle calls (certificate): 19\n"), "", False),
    )
    assert len(launches) == 2
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 11
    assert row["validation_calls"] == 19
    assert row["wall_s"] is not None
    assert "hessian failed" in row["stop_reason"]


class _Flat(Calculator):
    implemented_properties = ["energy", "forces"]

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        self.results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}


# Frames and atom fields of a CON section that ASE does not read.
_SECTIONS = {
    "band Forces": (3, ("fx", "fy", "fz")),
    "midpoint Forces": (1, ("fx", "fy", "fz")),
    "midpoint Velocities": (1, ("vx", "vy", "vz")),
}


@needs("readcon")
@pytest.mark.parametrize("source", ["endpoint", "midpoint", *_SECTIONS])
def test_a_scored_con_keeps_the_symbols_of_its_atoms(tmp_path, source):
    import readcon
    from ase.io import read

    from optbench.engines.molecular.gpridge_arm import _native_case, _score_con, _write_endpoints

    # The published atom order of Birkholz 05_cpht.
    reactant = Atoms("CHHCHCHCHCH", positions=np.random.default_rng(5).uniform(0.0, 6.0, (11, 3)))
    path, _product = _write_endpoints(reactant, reactant, tmp_path, 30.0)
    stored = read(path, index=0, format="eon", parallel=False)
    assert str(stored.symbols) == "C5H6"
    if source == "midpoint":
        template, path = path, tmp_path / "pos.con"
        _native_case().write_positions(template, stored.positions, path)
    elif source in _SECTIONS:
        count, fields = _SECTIONS[source]
        path = tmp_path / "sections.con"
        frame = readcon.ConFrame.from_ase(stored)
        for atom in frame.atoms:
            for field in fields:
                setattr(atom, field, 0.1)
        readcon.write_con(str(path), [frame] * count, precision=17)
        section = source.split()[1]
        assert f"{section} of Component 2" in path.read_text(encoding="utf-8")
        with pytest.raises(ValueError):
            read(path, index=":", format="eon", parallel=False)
        if count == 1:
            with pytest.raises(ValueError, match="fewer than two frames"):
                _native_case()._read_band_con(path)
    chosen, _counter = _score_con(path, reactant, _Flat())
    assert str(chosen.symbols) == "C5H6"
    assert np.allclose(chosen.positions, stored.positions, rtol=0.0, atol=1e-12)


def _earlier_attempt(work: Path) -> None:
    """Fill a seed directory whose attempt ended before row.json was written."""
    for folder in (
        ".rgpot-cache",
        "band.con.corpus",
        "dimer-trace/obs-archive",
        "obs-archive",
        "saddle/obs-archive",
    ):
        (work / folder).mkdir(parents=True)
        (work / folder / "data.mdb").write_text("stale")
    for name in (
        "band.h5",
        "environment.types.dat",
        "gp-state.npz",
        "gprn.err",
        "gprn.log",
        "gprn.out",
        "product.con",
        "reactant.con",
        "saddle/gprd.log",
        "seed-provenance.txt",
    ):
        (work / name).write_text("stale")
    _band(work / "band.con")


@pytest.mark.parametrize("panel", ["baker", "birkholz"])
def test_a_rerun_starts_without_the_earlier_outputs(tmp_path, monkeypatch, panel):
    _earlier_attempt(tmp_path / "cell")
    started = {}

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        for path in Path(cwd).iterdir():
            started[path.name] = path.read_text() if path.is_file() else None
        return 1, "", "", False

    _gprn_cell(tmp_path, monkeypatch, launch, panel=panel)
    inputs = {"product.con", "reactant.con"}
    if panel == "birkholz":
        inputs.add("environment.types.dat")
    assert set(started) == inputs | {".rgpot-cache"}
    assert "stale" not in started.values()


@pytest.mark.parametrize(
    ("panel", "code", "timed_out"),
    [
        ("baker", None, True),
        ("baker", 0, False),
        ("baker", 1, False),
        ("birkholz", 0, False),
        ("birkholz", 2, False),
    ],
)
def test_an_earlier_band_is_not_scored(tmp_path, monkeypatch, panel, code, timed_out):
    _earlier_attempt(tmp_path / "cell")

    def launch(argv, cwd, env, seconds):
        del argv, cwd, env, seconds
        return code, "Oracle calls (to convergence): 4\n", "", timed_out

    row, seen = _gprn_cell(tmp_path, monkeypatch, launch, panel=panel)
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert "gprn wrote no band.con" in row["stop_reason"]
    assert seen["gprd"] == 0


@pytest.mark.parametrize(
    ("missing", "reason"),
    [
        ("gprd", "no gprd"),
        ("gprn", "gprn was not found"),
        ("package", "needs calculator.package"),
        ("box", "needs calculator.box"),
        ("engine", "libuma_engine.so was not found"),
    ],
)
def test_a_failed_preflight_keeps_the_earlier_attempt(tmp_path, monkeypatch, missing, reason):
    from optbench.engines.molecular import gpridge_arm

    def files():
        return {path: path.read_bytes() for path in work.rglob("*") if path.is_file()}

    work = tmp_path / "cell"
    _earlier_attempt(work)
    before = files()
    driver = tmp_path / "gprn"
    driver.write_text("#!/bin/sh\nexit 0\n")
    driver.chmod(0o755)
    base = _Packaged()
    if missing in {"package", "box"}:
        setattr(base, missing, None)
    monkeypatch.delenv("GPR_UMA_ENGINE", raising=False)
    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    monkeypatch.setattr(
        gpridge_arm, "birkholz_blockers", lambda: "no gprd" if missing == "gprd" else ""
    )
    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: None if missing == "gprn" else driver)
    reactant, product = _pair()
    row = run_gpridge(reactant, product, base, 0, 1, 1, work, "birkholz")
    assert row["accepted"] is False
    assert reason in row["stop_reason"]
    assert files() == before


@pytest.mark.parametrize("panel", ["baker", "birkholz"])
def test_every_nested_book_goes_before_a_seed(tmp_path, monkeypatch, panel):
    work = tmp_path / "cell"
    outside = tmp_path / "outside"
    kept = [work / ".rgpot-cache/obs-archive", work / "notes", outside / "obs-archive"]
    stale = [work / "run/obs-archive", work / "run/deep/dimer-trace", work / "dimer-trace"]
    for folder in kept + stale:
        folder.mkdir(parents=True)
        (folder / "data.mdb").write_text("book")
    (work / "run/deep/obs-archive").symlink_to(outside, target_is_directory=True)
    (work / "obs-archive").symlink_to(outside, target_is_directory=True)
    (work / "linked").symlink_to(outside, target_is_directory=True)
    left = []

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        for folder in (work, work / "run", work / "run/deep"):
            left.extend(path.relative_to(cwd).as_posix() for path in folder.iterdir())
        return 1, "", "", False

    _gprn_cell(tmp_path, monkeypatch, launch, panel=panel)
    inputs = {"product.con", "reactant.con"}
    if panel == "birkholz":
        inputs.add("environment.types.dat")
    assert set(left) == inputs | {".rgpot-cache", "linked", "notes", "run", "run/deep"}
    assert all((folder / "data.mdb").read_text() == "book" for folder in kept)


@pytest.mark.parametrize("panel", ["baker", "birkholz"])
def test_endpoint_symlinks_are_unlinked_and_their_targets_stay(tmp_path, monkeypatch, panel):
    work = tmp_path / "cell"
    work.mkdir()
    outside = tmp_path / "outside"
    outside.mkdir()
    kept = {}
    for name in ("reactant.con", "product.con"):
        target = outside / name
        target.write_text(f"keep-{name}\n")
        kept[name] = target.read_bytes()
        (work / name).symlink_to(target)

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        for name in ("reactant.con", "product.con"):
            path = Path(cwd) / name
            assert path.is_file()
            assert not path.is_symlink()
            assert (outside / name).read_bytes() == kept[name]
        return 1, "", "", False

    row, _seen = _gprn_cell(tmp_path, monkeypatch, launch, panel=panel)
    assert row["accepted"] is False
    for name in ("reactant.con", "product.con"):
        assert (outside / name).read_bytes() == kept[name]
        assert not (work / name).is_symlink()


@pytest.mark.parametrize(
    "book",
    ["run/obs-archive", "dimer-trace/obs-archive", ".rgpot-cache/obs-archive", "link", "file"],
)
def test_only_the_book_beside_the_band_seeds_the_dimer(tmp_path, monkeypatch, book):
    from optbench.engines.molecular import gpridge_arm

    def launch(argv, cwd, env, seconds):
        del env, seconds
        assert Path(argv[0]).name == "gprn"
        _band(Path(cwd) / "band.con")
        if book == "link":
            (tmp_path / "outside").mkdir()
            (Path(cwd) / "obs-archive").symlink_to(tmp_path / "outside", target_is_directory=True)
        elif book == "file":
            (Path(cwd) / "obs-archive").write_text("book")
        else:
            (Path(cwd) / book).mkdir(parents=True)
        return 0, "Max-energy image index: 1\nOracle calls (to convergence): 4\n", "", False

    monkeypatch.setattr(gpridge_arm, "_native_case", _native)
    row, seen = _gprn_cell(tmp_path, monkeypatch, launch)
    assert seen["gprd"] == 0
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 4
    assert "gprn wrote no obs-archive" in row["stop_reason"]


def test_a_nested_book_does_not_replace_the_one_beside_the_band(tmp_path, monkeypatch):
    def reply(names, cwd):
        del names, cwd
        return 0, _dimer_log(0.74), "", False

    (tmp_path / "cell/.rgpot-cache/obs-archive").mkdir(parents=True)
    row, launches = _arm(tmp_path, monkeypatch, reply)
    seed = launches[1][launches[1].index("--gp-seed-archive") + 1]
    assert seed == str(tmp_path / "cell/obs-archive")
    assert row["accepted"] is True
    assert row["force_calls"] == 11
