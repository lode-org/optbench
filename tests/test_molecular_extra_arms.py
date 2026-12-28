"""Protocol knobs for the CatLearn, eOn, OPTIM and GPRidge molecular arms."""

import os
import re
import signal
import time
from pathlib import Path

import numpy as np
from ase import Atoms

from molecular_fixture import needs
from optbench.engines.molecular.catlearn_arm import (
    CATLEARN_IMAGES,
    CATLEARN_SPRING_EV_A2,
    _highest,
    cartesian_band,
    constructor_kwargs,
    mlneb_arguments,
)
from optbench.engines.molecular.eon_arm import eon_ini, run_eon_dimer, run_eon_neb, with_atomic_metric
from optbench.engines.molecular.gpridge_arm import (
    band_command,
    birkholz_blockers,
    dimer_command,
    dimer_parameters,
    run_gpridge,
)
from optbench.engines.molecular.optim_arm import OPTIM_BLOCKER, run_optim
from optbench.engines.molecular.protocol import FMAX_EV_A, WALL_S, midpoint
from optbench.engines.molecular.cell import runner
from optbench.engines.molecular.subprocess_budget import run_bounded


class _MiddleAtom:
    """Same one-dimensional saddle the radial relay uses for three atoms."""

    def __init__(self):
        self.results = {}

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=None):
        del properties, system_changes
        value = float(atoms.positions[1, 0] - 0.74)
        forces = np.zeros((len(atoms), 3))
        forces[1, 0] = -(4.0 * value**3 - 2.0 * value)
        self.results = {"energy": float(value**4 - value * value), "forces": forces}


class _SurfaceError(Exception):
    """An error type no arm names."""


class _BrokenSurface:
    """A calculator whose every evaluation raises."""

    def calculate(self, atoms=None, properties=("energy",), system_changes=None):
        raise _SurfaceError("no force")


class _RaisesAfterSearch(_MiddleAtom):
    """The rescore is the first repeated geometry. ``spare`` calls from it on return.

    The class is at module level because the CatLearn child unpickles it by name.
    """

    def __init__(self, spare):
        super().__init__()
        self.spare = spare
        self.searching = True
        self.last = None

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=None):
        if self.last is not None and np.array_equal(atoms.positions, self.last):
            self.searching = False
        self.last = atoms.positions.copy()
        if not self.searching:
            if self.spare == 0:
                raise _SurfaceError("no force")
            self.spare -= 1
        super().calculate(atoms, properties, system_changes)


class _KilledOnCall(_MiddleAtom):
    """The process that makes call ``turn`` dies in it. Turn 0 never comes.

    The CatLearn child counts on its own copy, so ``calls`` here is the parent's.
    """

    def __init__(self, turn):
        super().__init__()
        self.turn = turn
        self.calls = 0

    def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=None):
        self.calls += 1
        if self.calls == self.turn:
            os.kill(os.getpid(), signal.SIGKILL)
        super().calculate(atoms, properties, system_changes)


def _pair():
    reactant = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]])
    product = Atoms("H2", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
    return reactant, product


def test_runner_table_has_the_five_arms():
    expected = {"catlearn", "eon_neb", "eon_dimer", "optim", "gpridge"}
    for arm in expected:
        assert callable(runner(arm))


def test_catlearn_band_is_seeded_and_the_run_force_is_the_protocol():
    reactant, product = _pair()
    first, spring = cartesian_band(reactant, product, 1)
    second, _spring = cartesian_band(reactant, product, 2)
    assert CATLEARN_IMAGES == 11
    assert len(first) == 11
    assert isinstance(CATLEARN_IMAGES, int)
    assert np.allclose(first[0].positions, reactant.positions)
    assert np.allclose(first[-1].positions, product.positions)
    assert not np.allclose(first[1].positions, second[1].positions)
    assert spring == CATLEARN_SPRING_EV_A2
    assert spring == 5.0
    args = mlneb_arguments(Path("ML_NEB_catlearn.traj"))
    assert args["fmax"] == FMAX_EV_A
    assert args["steps"] == 100000
    assert args["sequential"] is False
    assert args["full_output"] is False
    assert args["ml_steps"] == 750
    built = constructor_kwargs(first, spring, object())
    assert built["prev_calculations"] is None
    assert built["n_images"] == 11
    assert built["k"] == 5.0
    assert built["interpolation"] is first
    assert built["mic"] is False
    assert built["neb_method"] == "improvedtangent"
    assert built["restart"] is False
    assert built["force_consistent"] is False


def test_eon_ini_uses_the_atomic_metric_and_the_cell_seed():
    neb = eon_ini("neb", "/model.pt2", 0, 1, "/engine.so", 4)
    dimer = eon_ini("dimer", "/model.pt2", 0, 1, "/engine.so", 4)
    assert "convergence_metric = max_atom" in neb
    assert "convergence_metric = norm" not in neb
    assert "images = 18" in neb
    assert "climbing_image_method = true" in neb
    assert "ci_mmf = false" in neb
    assert "random_seed = 4" in neb
    assert f"converged_force = {FMAX_EV_A}" in neb
    assert "max_iterations = 100000" in neb
    assert "min_mode_method = dimer" in dimer
    assert "improved = true" in dimer
    assert "images = 18" not in dimer
    assert "max_move = 0.1" in neb
    assert "max_move = 0.1" in dimer
    assert "spring = 5.0" in neb
    assert "energy_weighted = true" in neb
    assert "ew_ksp_min = 0.5" in neb
    assert "ew_ksp_max = 5.0" in neb
    assert "climbing_image_converged_only = true" in neb
    try:
        with_atomic_metric("convergence_metric = max_atom\n")
    except RuntimeError:
        pass
    else:
        raise AssertionError("a config without the norm line must fail")


def test_eon_dimer_start_is_the_midpoint_and_a_missing_client_fails(tmp_path, monkeypatch):
    reactant, product = _pair()
    guess = midpoint(reactant, product)
    assert np.allclose(guess.positions, 0.5 * (reactant.positions + product.positions))
    monkeypatch.setattr("optbench.engines.molecular.eon_arm.eon_client", lambda: None)
    row = run_eon_neb(reactant, product, object(), 0, 1, 1, tmp_path, "baker")
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert "eonclient" in row["stop_reason"]
    dimer = run_eon_dimer(reactant, product, object(), 0, 1, 1, tmp_path, "baker")
    assert "eonclient" in dimer["stop_reason"]


def test_eon_dimer_direction_matches_species_grouped_pos_con(tmp_path):
    import pytest
    from ase.io import read

    from optbench.engines.molecular.eon_arm import _write_geometries

    reactant = Atoms(
        "CHHOHH",
        positions=[
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [4.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
        ],
    )
    shifts = np.array(
        [
            [0.1, 0.0, 0.0],
            [0.2, 0.0, 0.0],
            [0.3, 0.0, 0.0],
            [0.4, 1.0, 0.0],
            [0.5, 0.0, 2.0],
            [0.6, 0.0, 3.0],
        ]
    )
    product = reactant.copy()
    product.set_positions(reactant.get_positions() + shifts, apply_constraint=False)
    _write_geometries("dimer", reactant, product, tmp_path, 30.0)
    pos = read(tmp_path / "pos.con", index=-1, format="eon", parallel=False)
    direction = np.loadtxt(tmp_path / "direction.dat")
    # The writer moves the oxygen, atom 3, behind the last two hydrogens.
    order = [0, 1, 2, 4, 5, 3]
    middle = 0.5 * (reactant.get_positions() + product.get_positions())
    assert pos.get_chemical_symbols() == ["C", "H", "H", "H", "H", "O"]
    assert np.allclose(pos.get_positions(), middle[order], rtol=0.0, atol=1e-12)
    assert np.allclose(direction, shifts[order], rtol=0.0, atol=1e-12)

    product.set_chemical_symbols("CHHHOH")
    with pytest.raises(ValueError, match="different chemical symbols"):
        _write_geometries("dimer", reactant, product, tmp_path, 30.0)


@needs("torch")
def test_eon_scores_only_the_saddle_this_attempt_wrote(tmp_path, monkeypatch):
    from ase.io import write

    from molecular_fixture import RadialSaddle

    class Base(RadialSaddle):
        package = "model.pt2"
        box = 30.0

    reactant, product = _pair()
    engine = tmp_path / "libuma_engine.so"
    engine.write_bytes(b"")
    monkeypatch.setenv("EON_ENGINE", str(engine))
    failed = tmp_path / "failed-client"
    failed.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "--version" ]; then\n'
        "  printf '%s\\n' '3.9.0'\n"
        "  exit 0\n"
        "fi\n"
        "if [ -f sp.con ] || [ -f saddle.con ] || [ -f results.dat ]; then\n"
        "  echo leftover >&2\n"
        "  exit 2\n"
        "fi\n"
        "printf '%s\\n' '12 force_calls_neb' > results.dat\n"
        "exit 1\n"
    )
    failed.chmod(0o755)
    monkeypatch.setenv("EON_CLIENT", str(failed))
    work = tmp_path / "failed"
    work.mkdir()
    stale = reactant.copy()
    stale.positions[1, 0] = 0.74
    stale.set_cell([30.0, 30.0, 30.0])
    stale.set_pbc(False)
    write(work / "sp.con", stale, format="eon")
    write(work / "saddle.con", stale, format="eon")
    (work / "results.dat").write_text("17 force_calls_neb\n")
    row = run_eon_neb(reactant, product, Base(), 0, 1, 1, work, "baker")
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 12
    assert row["wall_s"] is not None
    assert "return code 1" in row["stop_reason"]
    dimer_client = tmp_path / "dimer-client"
    dimer_client.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "--version" ]; then\n'
        "  printf '%s\\n' '3.9.0'\n"
        "  exit 0\n"
        "fi\n"
        "if [ -f saddle.con ] || [ -f results.dat ]; then\n"
        "  echo leftover >&2\n"
        "  exit 2\n"
        "fi\n"
        "printf '%s\\n' '9 force_calls_saddle' > results.dat\n"
        "exit 1\n"
    )
    dimer_client.chmod(0o755)
    monkeypatch.setenv("EON_CLIENT", str(dimer_client))
    dimer_work = tmp_path / "dimer"
    dimer_work.mkdir()
    write(dimer_work / "saddle.con", stale, format="eon")
    (dimer_work / "results.dat").write_text("17 force_calls_saddle\n")
    dimer = run_eon_dimer(reactant, product, Base(), 0, 1, 1, dimer_work, "baker")
    assert dimer["accepted"] is False
    assert dimer["fmax_eV_A"] is None
    assert dimer["force_calls"] == 9
    assert dimer["wall_s"] is not None
    assert "return code 1" in dimer["stop_reason"]
    good = tmp_path / "good.con"
    frame = reactant.copy()
    frame.positions[1, 0] = 0.74
    frame.set_cell([30.0, 30.0, 30.0])
    frame.set_pbc(False)
    write(good, frame, format="eon")
    scored = tmp_path / "scored-client"
    scored.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "--version" ]; then\n'
        "  printf '%s\\n' '3.9.0'\n"
        "  exit 0\n"
        "fi\n"
        "if [ -f sp.con ] || [ -f results.dat ]; then\n"
        "  echo leftover >&2\n"
        "  exit 2\n"
        "fi\n"
        f'cp "{good}" sp.con\n'
        "printf '%s\\n' '4 force_calls_neb' > results.dat\n"
        "exit 0\n"
    )
    scored.chmod(0o755)
    monkeypatch.setenv("EON_CLIENT", str(scored))
    scored_work = tmp_path / "scored"
    scored_work.mkdir()
    far = reactant.copy()
    far.positions[1, 0] = 0.40
    far.set_cell([30.0, 30.0, 30.0])
    far.set_pbc(False)
    write(scored_work / "sp.con", far, format="eon")
    (scored_work / "results.dat").write_text("99 force_calls_neb\n")
    done = run_eon_neb(reactant, product, Base(), 0, 1, 1, scored_work, "baker")
    assert done["force_calls"] == 4
    assert done["fmax_eV_A"] is not None
    assert done["fmax_eV_A"] < 1e-8
    assert done["accepted"] is True

    class Boom(Base):
        def calculate(self, atoms=None, properties=("energy",), system_changes=None):
            raise RuntimeError("rescore failed")

    lost = run_eon_neb(reactant, product, Boom(), 0, 1, 1, scored_work, "baker")
    assert lost["accepted"] is False
    assert lost["fmax_eV_A"] is None
    assert lost["force_calls"] == 4
    assert lost["wall_s"] is not None
    assert "rescore failed" in lost["stop_reason"]


def test_optim_names_the_missing_relay_and_does_not_claim_a_run(tmp_path, monkeypatch):
    monkeypatch.delenv("OPTIM_BIN", raising=False)
    monkeypatch.setattr("optbench.engines.molecular.optim_arm.find_optim", lambda: None)
    reactant, product = _pair()
    row = run_optim(reactant, product, object(), 0, 1, 1, tmp_path, "baker")
    assert row["accepted"] is False
    assert row["optimizer_stopped"] is False
    assert row["force_calls"] is None
    assert row["wall_s"] is None
    assert "fmlip_relay.py" in row["stop_reason"]
    assert "fmlip_relay.py" in OPTIM_BLOCKER
    for name in ("Sella", "geomeTRIC", "pysisyphus", "Lennard-Jones"):
        assert name not in row["stop_reason"]


def test_optim_refuses_an_executable_without_the_relay(tmp_path, monkeypatch):
    script = tmp_path / "OPTIM"
    script.write_text("#!/bin/sh\necho should-not-run\n")
    script.chmod(0o755)
    monkeypatch.setenv("OPTIM_BIN", str(script))
    reactant, product = _pair()
    row = run_optim(reactant, product, object(), 0, 1, 1, tmp_path, "baker")
    assert row["force_calls"] is None
    assert row["accepted"] is False
    assert "should-not-run" not in row["stop_reason"]
    assert not (tmp_path / "optim.out").exists()


def test_optim_odata_is_an_ase_band():
    from optbench.engines.molecular.optim_arm import INTERIOR_IMAGES, MAX_ITERATIONS, NEBK, odata_text, rms_token

    text = odata_text(
        Path("/tmp/reactant.xyz"),
        Path("/tmp/python"),
        Path("/tmp/softwarewales"),
        "uma",
        "/tmp/model.pt2",
        0,
        1,
        2,
        MAX_ITERATIONS,
        3,
    )
    lines = text.splitlines()
    assert lines[0].split()[0] == "ASE"
    assert lines[1] == f"NEWNEB {INTERIOR_IMAGES} {MAX_ITERATIONS} {rms_token(2)}"
    assert not any(line.startswith("SQVV") for line in lines)
    assert f"NEBK {NEBK}" in lines
    assert "NONEBMIND" in lines
    assert "NEBSTOP" not in lines
    assert "OPTIMIZETS" in lines
    assert "CANDIDATES high" in lines
    assert any(line.startswith("BFGSTS ") for line in lines)
    assert "NOHESS" in lines
    assert "SAVECANDIDATES" in lines
    assert "ALLPOINTS" in lines
    assert "DUMPNEBXYZ 1" in lines
    assert "RANSEED 3" in lines
    assert "POINTS" not in lines
    assert "TSSTOP" not in lines
    assert f"CONVERGE 0.02 {rms_token(2)}" in lines
    for line in (
        "BFGSTS 500 10 100 0.01 100",
        "BFGSTSPC 1.0",
        "BFGSTSTOL 0.0001",
        "STEPS 1000",
        "MAXSTEP 0.2",
        "MINMAX 0.01",
        "MAXMAX 0.5",
        "TRAD 2.0",
        "UPDATES 4 4 4 4",
        "MAXBFGS 0.2 0.2 0.2 0.2",
        "DGUESS 0.1 0.1 0.001",
        "NEBMAXERISE 0.001",
        "USEDIAG 2",
        "SECDIFF 0.001",
    ):
        assert line in lines, line
    # keywords.F90 reads numbers without an exponent.
    for line in lines[1:]:
        assert not any("e" in item.lower() for item in line.split()[1:] if item[:1].isdigit()), line
    for name in ("Sella", "geomeTRIC", "pysisyphus", "Lennard-Jones"):
        assert name not in text


def test_optim_reads_its_own_refined_transition_state(tmp_path):
    from optbench.engines.molecular.optim_arm import _refined

    reactant, _product = _pair()
    n_atoms = len(reactant)
    saved = np.asarray(reactant.get_positions(), dtype=float) + 0.125
    (tmp_path / "points1.out").write_bytes(np.asarray(saved, dtype="<f8").tobytes())
    refined = _refined(tmp_path, reactant)
    assert np.allclose(refined.get_positions(), saved)
    assert refined.info["optim_scored"] == "points1.out"

    (tmp_path / "points1.out").write_bytes(b"short")
    later = saved + 0.25
    rows = []
    for frame in (saved, later):
        for xyz in frame:
            rows.append(f" {xyz[0]:.10f} {xyz[1]:.10f} {xyz[2]:.10f}")
    # BFGSTS dumps the band image it starts from before its first step.
    (tmp_path / "points").write_text("\n".join(rows[:n_atoms]) + "\n")
    assert _refined(tmp_path, reactant) is None
    (tmp_path / "points").write_text("\n".join(rows) + "\n")
    refined = _refined(tmp_path, reactant)
    assert np.allclose(refined.get_positions(), later)
    assert refined.info["optim_scored"] == "the last BFGSTS points frame"

    (tmp_path / "points").write_text("\n".join(rows) + "\n 0.0 0.0\n")
    refined = _refined(tmp_path, reactant)
    assert np.allclose(refined.get_positions(), later)
    assert n_atoms == len(refined)


def test_relay_compute_returns_the_radial_h2_energy():
    import socket
    import struct
    import threading

    from optbench.engines.molecular.fmlip_relay import serve

    port = 45731
    box = {}

    def _run():
        box["code"] = serve(
            [
                "--port",
                str(port),
                "--backend",
                "radial",
                "--model",
                "radial",
                "--device",
                "cpu",
                "--e-to-ev",
                "1",
                "--l-to-ang",
                "1",
            ]
        )

    thread = threading.Thread(target=_run)
    thread.start()
    deadline = time.monotonic() + 5
    client = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    while True:
        try:
            client.connect(("127.0.0.1", port))
            break
        except ConnectionRefusedError:
            if time.monotonic() > deadline:
                raise
            time.sleep(0.02)
    natoms = 2
    payload = struct.pack("<i", 1)
    payload += struct.pack("<i", natoms)
    payload += struct.pack("<2i", 1, 1)
    payload += struct.pack("<6d", 0.0, 0.0, 0.0, 0.4, 0.0, 0.0)
    payload += struct.pack("<9d", *([0.0] * 9))
    payload += struct.pack("<3i", 0, 0, 0)
    payload += struct.pack("<i", 0)
    payload += struct.pack("<i", 0)
    payload += struct.pack("<i", 1)
    client.sendall(payload)
    status = struct.unpack("<i", _recv(client, 4))[0]
    energy = struct.unpack("<d", _recv(client, 8))[0]
    client.sendall(struct.pack("<i", 2))
    client.close()
    thread.join(5)
    value = 0.4 - 0.74
    assert status == 0
    assert energy == value**4 - value * value
    assert box["code"] == 0


def test_relay_reads_a_compute_frame_across_the_poll_timeout():
    import socket
    import struct
    import threading

    from optbench.engines.molecular.fmlip_relay import serve

    with socket.socket() as probe:
        probe.bind(("127.0.0.1", 0))
        port = probe.getsockname()[1]
    box = {}

    def _run():
        try:
            box["code"] = serve(
                [
                    "--port",
                    str(port),
                    "--backend",
                    "radial",
                    "--model",
                    "radial",
                    "--device",
                    "cpu",
                    "--e-to-ev",
                    "1",
                    "--l-to-ang",
                    "1",
                ]
            )
        except Exception as exc:
            box["exc"] = exc

    thread = threading.Thread(target=_run)
    thread.start()
    deadline = time.monotonic() + 5
    client = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    while True:
        try:
            client.connect(("127.0.0.1", port))
            break
        except ConnectionRefusedError:
            if time.monotonic() > deadline:
                raise
            time.sleep(0.02)
    natoms = 2
    client.sendall(struct.pack("<i", 1))
    time.sleep(1.3)
    payload = struct.pack("<i", natoms)
    payload += struct.pack("<2i", 1, 1)
    payload += struct.pack("<6d", 0.0, 0.0, 0.0, 0.4, 0.0, 0.0)
    payload += struct.pack("<9d", *([0.0] * 9))
    payload += struct.pack("<3i", 0, 0, 0)
    payload += struct.pack("<i", 0)
    payload += struct.pack("<i", 0)
    payload += struct.pack("<i", 1)
    client.sendall(payload)
    status = struct.unpack("<i", _recv(client, 4))[0]
    energy = struct.unpack("<d", _recv(client, 8))[0]
    client.sendall(struct.pack("<i", 2))
    client.close()
    thread.join(8)
    value = 0.4 - 0.74
    assert "exc" not in box
    assert status == 0
    assert energy == value**4 - value * value
    assert box["code"] == 0


def _recv(sock, nbytes):
    parts = bytearray()
    while len(parts) < nbytes:
        chunk = sock.recv(nbytes - len(parts))
        if not chunk:
            raise ConnectionError("short relay reply")
        parts += chunk
    return bytes(parts)


def _band_stays_finite(path: Path) -> bool:
    from ase.io import read

    frames = read(str(path), index=":", format="xyz")
    if not isinstance(frames, list):
        frames = [frames]
    return all(np.isfinite(frame.get_positions()).all() for frame in frames)


def _fresh_fmax_of_the_highest_interior_image(path: Path, reactant, width: int) -> float:
    from ase.io import read

    from optbench.engines.molecular.protocol import atomic_fmax

    frames = read(str(path), index=":", format="xyz")[-width:]
    best = None
    for frame in frames[1:-1]:
        probe = reactant.copy()
        probe.set_positions(frame.get_positions(), apply_constraint=False)
        surface = _MiddleAtom()
        surface.calculate(probe)
        energy = surface.results["energy"]
        if best is None or energy >= best[0]:
            best = (energy, atomic_fmax(surface.results["forces"]))
    return best[1]


def test_optim_binary_steps_the_radial_band(tmp_path):
    import pytest

    from optbench.engines.molecular.optim_arm import INTERIOR_IMAGES, ase_relay_binary, search

    binary = os.environ.get("OPTIM_BIN", "")
    if not binary or not ase_relay_binary(Path(binary)):
        pytest.skip("OPTIM_BIN is not an ASE OPTIM executable")
    bands = {
        "h2": (
            Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]]),
            Atoms("H2", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]]),
        ),
        "h3": (
            Atoms("H3", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.4, 0.0], [0.0, 1.0, 0.0]]),
        ),
    }
    for name, (reactant, product) in bands.items():
        work = tmp_path / name
        row = search(
            reactant,
            product,
            _MiddleAtom(),
            0,
            1,
            3,
            work,
            "baker",
            backend="radial",
            model="radial",
            iterations=8,
        )
        assert row["library"] == "optim"
        assert row["force_calls"] is not None and row["force_calls"] > INTERIOR_IMAGES
        assert row["fmax_eV_A"] == row["fmax_eV_A"]
        assert "SQVV" not in row["geometry_note"]
        assert "NEWNEB LBFGS" in row["geometry_note"]
        assert "fmlip_relay.py" in row["geometry_note"]
        band = work / "neb.xyz"
        assert band.is_file()
        assert _band_stays_finite(band), name
        from optbench.engines.molecular.optim_arm import _refined
        from optbench.engines.molecular.protocol import atomic_fmax
        refined = _refined(work, reactant)
        assert refined is not None, name
        assert row["stop_reason"] == "OPTIM exit 0, scored points1.out", name
        surface = _MiddleAtom()
        surface.calculate(refined)
        fresh = atomic_fmax(surface.results["forces"])
        assert abs(row["fmax_eV_A"] - fresh) < 1e-9, name


def test_catlearn_scores_the_last_internal_oracle_point():
    """The last interior training row is the score when an earlier point is higher."""
    reactant, _product = _pair()

    class Neb:
        list_train = np.array(
            [
                [0.0, 0.0, 0.0, 0.40, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.10, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.55, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.80, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.70, 0.0, 0.0],
            ]
        )
        list_targets = np.array([[0.1], [0.2], [0.4], [3.5], [0.3]])

    class Counter:
        calc = object()

    chosen = _highest(Neb(), reactant, Counter())
    assert np.allclose(chosen.positions[1], [0.70, 0.0, 0.0])


def test_catlearn_skips_an_endpoint_copy_and_drops_the_stale_force():
    """A repeated endpoint is not the score, even when its energy is larger."""
    reactant, product = _pair()

    class Neb:
        list_train = np.array(
            [
                [0.0, 0.0, 0.0, 0.40, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.10, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.55, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.40, 0.0, 0.0],
                [0.0, 0.0, 0.0, 1.10, 0.0, 0.0],
                [0.0, 0.0, 0.0, 0.70, 0.0, 0.0],
            ]
        )
        list_targets = np.array([[0.1], [0.2], [1.0], [9.0], [8.0], [1.5]])

    class Calc:
        def __init__(self):
            self.results = {"energy": 9.0, "forces": np.ones((2, 3))}

    class Counter:
        def __init__(self):
            self.calc = Calc()

    counter = Counter()
    chosen = _highest(Neb(), reactant, counter)
    assert np.allclose(chosen.positions[1], [0.70, 0.0, 0.0])
    assert counter.calc.results == {}
    assert not np.allclose(chosen.positions, reactant.positions)
    assert not np.allclose(chosen.positions, product.positions)




def test_catlearn_keeps_the_clock_when_the_run_raises(tmp_path, monkeypatch):
    from optbench.engines.molecular import catlearn_arm
    from molecular_fixture import RadialSaddle

    class Boom:
        def __init__(self, *args, **kwargs):
            del args, kwargs

        def run(self, **kwargs):
            del kwargs
            raise RuntimeError("surrogate stopped")

    monkeypatch.setattr(catlearn_arm, "_load_mlneb", lambda: Boom)
    monkeypatch.setattr(catlearn_arm, "WALL_S", 15)
    reactant, product = _pair()
    row = catlearn_arm.run_catlearn(
        reactant,
        product,
        RadialSaddle(),
        0,
        1,
        1,
        tmp_path,
        "baker",
    )
    assert row["accepted"] is False
    assert row["wall_s"] is not None
    assert row["wall_s"] >= 0
    assert row["force_calls"] == 0
    assert "surrogate stopped" in row["stop_reason"]


@needs("catlearn")
def test_catlearn_force_loop_stores_scalars():
    from optbench.engines.molecular import catlearn_arm

    catlearn_arm._load_mlneb()
    from catlearn.optimize import mlneb

    class Quadratic:
        def predict(self, test_fp, uncertainty=False):
            del uncertainty
            rows = np.asarray(test_fp, dtype=float)
            return {"prediction": 0.5 * np.sum(rows**2, axis=1, keepdims=True)}

    atoms = Atoms("H", positions=[[0.25, -0.5, 1.0]])
    for index in (np.arange(3), np.arange(3).reshape(-1, 1)):
        atoms.calc = mlneb.ASECalc(
            gp=Quadratic(), index_constraints=index, scaling_targets=2.0
        )
        assert abs(atoms.get_potential_energy() - 2.65625) < 1e-12
        assert np.allclose(atoms.get_forces(), [[-0.25, 0.5, -1.0]], rtol=0.0, atol=1e-9)


def test_a_wall_killed_catlearn_counts_its_search_calls(tmp_path, monkeypatch):
    from ase.io import write

    from optbench.engines.molecular import catlearn_arm
    from molecular_fixture import RadialSaddle
    from optbench.engines.molecular.protocol import atomic_fmax

    reactant, product = _pair()
    interior = [
        Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]]) for x in (0.60, 0.80, 0.70)
    ]

    def killed(argv, cwd, env, seconds):
        del argv, env, seconds
        write(Path(cwd) / "evaluated_structures.traj", [reactant, product, *interior])
        return -9, "", "", True

    monkeypatch.setattr(catlearn_arm, "run_bounded", killed)
    row = catlearn_arm.run_catlearn(
        reactant, product, RadialSaddle(), 0, 1, 1, tmp_path, "baker"
    )
    assert row["stop_reason"] == "CatLearn wall"
    assert row["wall_s"] == catlearn_arm.WALL_S
    # Three oracle points after the two endpoints, and the rescore of the last one.
    assert row["force_calls"] == 3 + 1
    probe = interior[-1].copy()
    probe.calc = RadialSaddle()
    assert row["fmax_eV_A"] == atomic_fmax(probe.get_forces())

    (tmp_path / "evaluated_structures.traj").unlink()

    def reordered(argv, cwd, env, seconds):
        del argv, env, seconds
        write(Path(cwd) / "evaluated_structures.traj", [*interior, reactant, product])
        return -9, "", "", True

    monkeypatch.setattr(catlearn_arm, "run_bounded", reordered)
    row = catlearn_arm.run_catlearn(
        reactant, product, RadialSaddle(), 0, 1, 1, tmp_path, "baker"
    )
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None


def _catlearn_wall_row(
    tmp_path, monkeypatch, base, spoil=None, ledger=None, ended=(None, "", "", True)
):
    """The parent row of a child that evaluated three interior points.

    ``ended`` is the ``run_bounded`` result. The wall killed the child by default.
    """
    from ase.io import write

    from optbench.engines.molecular import catlearn_arm

    reactant, product = _pair()
    interior = [
        Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]]) for x in (0.60, 0.80, 0.70)
    ]

    def killed(argv, cwd, env, seconds):
        del argv, env, seconds
        path = Path(cwd) / "evaluated_structures.traj"
        frames = [reactant, product, *interior]
        write(path, frames, format="traj", parallel=False, append=False)
        if spoil is not None:
            path.write_bytes(spoil(path.read_bytes()))
        if ledger is not None:
            catlearn_arm._save_search_calls(Path(cwd) / catlearn_arm.SEARCH_LEDGER, ledger)
        return ended

    monkeypatch.setattr(catlearn_arm, "run_bounded", killed)
    return catlearn_arm.run_catlearn(reactant, product, base, 0, 1, 1, tmp_path, "baker")


def test_every_cut_of_a_catlearn_trajectory_keeps_its_whole_frames(tmp_path):
    from ase.io import write
    from ase.io.ulm import ulmopen

    from optbench.engines.molecular.catlearn_arm import _whole_frames

    # 45 frames cross both moves of the offset table, behind item 2 and item 43.
    frames = [
        Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4 + 0.01 * index, 0.0, 0.0]])
        for index in range(45)
    ]
    path = tmp_path / "evaluated_structures.traj"
    write(path, frames)
    data = path.read_bytes()
    with ulmopen(path) as items:
        starts = [int(offset) for offset in items._offsets]
    ends = [start + 8 + int.from_bytes(data[start : start + 8], "little") for start in starts]
    cuts = {0, 40, 56, len(data) - 20, len(data)}
    cuts.update(end + shift for end in ends for shift in (-1, 0, 1, 100))
    for cut in sorted(cut for cut in cuts if cut <= len(data)):
        path.write_bytes(data[:cut])
        found = _whole_frames(path)
        assert len(found) == sum(end <= cut for end in ends), cut
        for frame, kept in zip(frames, found):
            assert np.array_equal(kept.positions, frame.positions), cut


def test_a_torn_catlearn_trajectory_keeps_the_completed_calls(tmp_path, monkeypatch):
    from molecular_fixture import RadialSaddle
    from optbench.engines.molecular.protocol import atomic_fmax

    row = _catlearn_wall_row(tmp_path, monkeypatch, RadialSaddle(), lambda data: data[:-20])
    assert row["stop_reason"] == "CatLearn wall"
    # Two whole interior frames, and the rescore of the second.
    assert row["force_calls"] == 2 + 1
    probe = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.80, 0.0, 0.0]])
    probe.calc = RadialSaddle()
    assert row["fmax_eV_A"] == atomic_fmax(probe.get_forces())

    # The child saved three calls, so the torn third frame is still counted.
    row = _catlearn_wall_row(tmp_path, monkeypatch, RadialSaddle(), lambda data: data[:-20], 3)
    assert row["force_calls"] == 3 + 1

    row = _catlearn_wall_row(tmp_path, monkeypatch, RadialSaddle(), lambda data: data[:40], 3)
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 3


def test_a_catlearn_rescore_error_keeps_the_search_calls(tmp_path, monkeypatch):
    row = _catlearn_wall_row(tmp_path, monkeypatch, _BrokenSurface())
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 3
    assert "no force" in row["traceback"]


def test_the_catlearn_ledger_counts_completed_search_calls_only(tmp_path):
    from molecular_fixture import RadialSaddle
    from optbench.engines.molecular.catlearn_arm import _saved_search_calls, _search_ledger
    from optbench.engines.molecular.protocol import CountingCalculator

    class Third(RadialSaddle):
        def calculate(self, atoms=None, properties=("energy",), system_changes=None):
            if atoms.positions[1, 0] > 0.9:
                raise RuntimeError("no force")
            super().calculate(atoms, properties, system_changes)

    ledger = tmp_path / "search_calls.txt"
    assert _saved_search_calls(ledger) is None
    counter = CountingCalculator(Third())
    atoms, _product = _pair()
    atoms.calc = counter.calc
    try:
        with _search_ledger(counter, ledger):
            assert _saved_search_calls(ledger) == 0
            for index, x in enumerate((0.60, 0.80, 1.00)):
                atoms.positions[1, 0] = x
                atoms.get_forces()
                assert _saved_search_calls(ledger) == index + 1
    except RuntimeError:
        pass
    assert counter.n_calls == 3
    assert _saved_search_calls(ledger) == 2
    # The rescore and the Hessian run after the search and are not search calls.
    atoms.positions[1, 0] = 0.70
    atoms.get_forces()
    assert counter.n_calls == 4
    assert _saved_search_calls(ledger) == 2


def test_the_catlearn_child_bills_only_calls_that_returned(tmp_path, monkeypatch):
    from optbench.engines.molecular import catlearn_arm

    reactant, product = _pair()

    class TwoPoints:
        """A search of two interior points. The second is the saddle."""

        def __init__(self, start, end, **kwargs):
            self.calc = kwargs["ase_calc"]
            self.list_train = np.array([start.positions.ravel(), end.positions.ravel()])
            self.list_targets = np.zeros((2, 1))

        def run(self, **kwargs):
            del kwargs
            for x in (0.60, 0.74):
                atoms = Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]])
                atoms.calc = self.calc
                atoms.get_forces()
                self.list_train = np.vstack([self.list_train, atoms.positions.ravel()])
                self.list_targets = np.vstack([self.list_targets, [[0.0]]])

    class RaisesOn(_MiddleAtom):
        def __init__(self, turn, error):
            super().__init__()
            self.turn = turn
            self.error = error

        def calculate(self, atoms=None, properties=("energy", "forces"), system_changes=None):
            self.turn -= 1
            if self.turn == 0:
                raise self.error("no force")
            super().calculate(atoms, properties, system_changes)

    monkeypatch.setattr(catlearn_arm, "_load_mlneb", lambda: TwoPoints)
    # Calls 1 and 2 freeze the endpoints, 3 and 4 are the search, 5 is the
    # rescore, and 6 to 18 are the index-one check.
    billed = {1: 0, 2: 0, 3: 0, 4: 1, 5: 2, 6: 3, 9: 3, 18: 3, 19: 3}
    for error in (_SurfaceError, TimeoutError):
        for turn, expected in billed.items():
            name = f"{error.__name__}-{turn}"
            row = catlearn_arm._run_catlearn_here(
                reactant, product, RaisesOn(turn, error), 0, 1, 1, tmp_path / name, "baker"
            )
            assert row["validation_calls"] == (13 if turn == 19 else 0), name
            if turn == 4 and error is TimeoutError:
                # A stopped search still rescores the point it reached.
                assert row["stop_reason"] == "CatLearn wall", name
                assert row["force_calls"] == expected + 1, name
                continue
            assert row["force_calls"] == expected, name
            if turn < 19:
                assert row["accepted"] is False, name
                assert row["fmax_eV_A"] is None, name


@needs("catlearn")
def test_a_real_catlearn_child_does_not_bill_a_raised_call(tmp_path, monkeypatch):
    from optbench.engines.molecular.catlearn_arm import SEARCH_LEDGER, run_catlearn

    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parent))
    reactant, product = _pair()
    # The rescore raises first, and then the second call of the index-one check.
    for spare, rescored in ((0, 0), (2, 1)):
        work = tmp_path / str(spare)
        row = run_catlearn(
            reactant, product, _RaisesAfterSearch(spare), 0, 1, 1, work, "baker"
        )
        # The child exited 0 with this row, so the parent did not rebuild it.
        assert (work / "catlearn_row.pkl").is_file(), spare
        assert row["stop_reason"] == "_SurfaceError: no force", spare
        assert row["accepted"] is False, spare
        searched = int((work / SEARCH_LEDGER).read_text())
        assert searched > 0, spare
        assert row["force_calls"] == searched + rescored, spare


def test_a_crashed_catlearn_child_is_not_rescored(tmp_path, monkeypatch):
    from optbench.engines.molecular import catlearn_arm

    silent = "RuntimeError: CatLearn child exit -11"
    # The trajectory left behind, the saved calls, stderr, the billed calls and the reason.
    cases = (
        (None, 3, "warning\nSegmentation fault\n", 3, "RuntimeError: Segmentation fault"),
        (None, None, "", 3, silent),
        (lambda data: data[:-20], None, "", 2, silent),
        (lambda data: data[:-20], 3, "", 3, silent),
        (lambda data: b"", 3, "", 3, silent),
        (lambda data: b"", None, "", None, silent),
    )
    for index, (spoil, ledger, stderr, billed, reason) in enumerate(cases):
        base = _KilledOnCall(0)
        ended = (-11, "", stderr, False)
        row = _catlearn_wall_row(tmp_path, monkeypatch, base, spoil, ledger, ended)
        assert base.calls == 0, index
        assert row["accepted"] is False, index
        assert row["force_calls"] == billed, index
        assert row["validation_calls"] == 0, index
        assert row["fmax_eV_A"] is None, index
        assert row["stop_reason"] == reason, index

    # The child died before it wrote a file.
    monkeypatch.setattr(catlearn_arm, "run_bounded", lambda *args: (-9, "", "", False))
    row = catlearn_arm.run_catlearn(*_pair(), base, 0, 1, 1, tmp_path, "baker")
    assert row["force_calls"] is None
    assert row["stop_reason"] == "RuntimeError: CatLearn child exit -9"


@needs("catlearn")
def test_a_real_crashed_catlearn_child_keeps_its_search_calls(tmp_path, monkeypatch):
    from optbench.engines.molecular.catlearn_arm import run_catlearn

    monkeypatch.setenv("PYTHONPATH", str(Path(__file__).resolve().parent))
    # Calls 1 and 2 are the endpoints, so two search calls returned before call 5.
    base = _KilledOnCall(5)
    row = run_catlearn(*_pair(), base, 0, 1, 1, tmp_path, "baker")
    assert base.calls == 0
    assert row["accepted"] is False
    assert row["force_calls"] == 2
    assert row["fmax_eV_A"] is None
    assert row["stop_reason"] == "RuntimeError: CatLearn child exit -9"


def test_an_object_inside_array_bytes_is_not_a_catlearn_frame(tmp_path):
    from ase.io import read, write
    from ase.io.ulm import ulmopen

    from optbench.engines.molecular.catlearn_arm import _whole_frames

    rng = np.random.default_rng(1)
    path = tmp_path / "evaluated_structures.traj"
    write(path, [Atoms("H20", positions=rng.normal(size=(20, 3))) for _ in range(5)], format="traj")
    data = path.read_bytes()
    intact = read(path, index=":", format="traj")
    with ulmopen(path) as items:
        lengths = [int(offset) for offset in items._offsets]
    for index, length in enumerate(lengths):
        # The 60 position components end where the length of the JSON begins.
        first = length - 60 * 8
        at = first + 10 * 8
        size = int.from_bytes(data[length : length + 8], "little")
        planted = (
            b'{"x":1}',
            b'{"positions.":1}',
            # The JSON of this frame, whose arrays end behind the copy.
            data[length + 8 : length + 8 + size],
            # The others name an array that fills the bytes before them, as a frame does.
            b'{"positions.":{"ndarray":[[10],"float64",%d]}}' % first,
            b'{"cell":[],"positions.":{"ndarray":[[3,3],"float64",%d]}}' % (first + 8),
            b'{"cell":[],"positions.":{"ndarray":[[10],"float64",%d]}}' % first,
            # From the first byte behind the header, over every earlier frame.
            b'{"cell":[],"positions.":{"ndarray":[[%d],"float64",56]}}' % (at // 8 - 7),
        )
        # ASE reads this one behind a frame, and in the last frame it ties the whole file.
        readable = b'{"cell":[1,1,1],"tags.":{"ndarray":[[20],"int8",%d]},' % first
        readable += b'"positions.":{"ndarray":[[20,3],"int8",%d]}}' % (first + 20)
        for plant in (*planted, readable):
            spoiled = bytearray(data)
            spoiled[at : at + 8 + len(plant)] = len(plant).to_bytes(8, "little") + plant
            path.write_bytes(spoiled)
            found = _whole_frames(path)
            assert len(found) == 5, (index, plant)
            for kept, whole in zip(found, read(path, index=":")):
                assert kept.positions.tobytes() == whole.positions.tobytes(), (index, plant)
        # The same bytes in the frame a kill tore, and the frames before it.
        for plant in planted:
            torn = bytearray(data[: length + 40])
            torn[at : at + 8 + len(plant)] = len(plant).to_bytes(8, "little") + plant
            path.write_bytes(torn)
            found = _whole_frames(path)
            assert len(found) == index, (index, plant)
            for kept, whole in zip(found, intact):
                assert kept.positions.tobytes() == whole.positions.tobytes(), (index, plant)


def _prefixed(text: bytes) -> bytes:
    """An object as ulm writes it, behind the length of its JSON."""
    return len(text).to_bytes(8, "little") + text


def _object_run(at: int, count: int) -> bytes:
    """Objects from byte ``at`` on that ASE cannot read, chained as the items of a file are."""
    # The first frame of a file begins at byte 56.
    run, first = b"", 56
    for index in range(1, count + 1):
        here = at + len(run)
        run += _prefixed(b'{"positions.":{"ndarray":[[%d],"u1",%d]}}' % (here - first, first))
        # ulm pads to eight bytes, and the offset table moves behind item 2.
        run += b"#" * (-(at + len(run)) % 8 + (336 if index == 2 else 0))
        first = at + len(run)
    return run


def test_objects_ase_cannot_read_do_not_drop_the_frames_before_them(tmp_path, monkeypatch):
    from ase.io import write

    from molecular_fixture import RadialSaddle
    from optbench.engines.molecular.catlearn_arm import _whole_frames
    from optbench.engines.molecular.protocol import atomic_fmax

    path = tmp_path / "evaluated_structures.traj"
    for count in (1, 2, 3, 5):
        frames = [
            Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4 + 0.1 * index, 0.0, 0.0]])
            for index in range(count)
        ]
        write(path, frames, format="traj")
        data = path.read_bytes()
        header = b'{"version":1,"pbc":[0,0,0],"numbers":[1],"cell":[],'
        array = b'"positions.":{"ndarray":[[%d],"u1",56]}}' % (len(data) - 56)
        # The objects are in the array bytes of the next frame, which a kill tore.
        torn = {
            "tie": _object_run(len(data), count),
            "longer": _object_run(len(data), count + 1),
            "KeyError": _prefixed(header + b'"constraints":"[{}]",' + array),
            "VersionTooOldError": _prefixed(header + b'"ase_version":"99.0.0",' + array),
            "SyntaxError": _prefixed(b'{"positions.":{"ndarray":[[1],"(1,",56]}}'),
            "OverflowError": _prefixed(b'{"positions.":{"ndarray":[[1%0400d,0.5],"u1",56]}}' % 0),
        }
        for name, tail in torn.items():
            path.write_bytes(data + tail)
            found = _whole_frames(path)
            assert len(found) == count, (count, name)
            for kept, whole in zip(found, frames):
                assert np.array_equal(kept.positions, whole.positions), (count, name)

    # Two endpoints and three interior frames, then a torn frame that ties the five.
    row = _catlearn_wall_row(
        tmp_path, monkeypatch, RadialSaddle(), lambda data: data + _object_run(len(data), 5)
    )
    assert row["stop_reason"] == "CatLearn wall"
    assert row["force_calls"] == 3 + 1
    probe = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.70, 0.0, 0.0]])
    probe.calc = RadialSaddle()
    assert row["fmax_eV_A"] == atomic_fmax(probe.get_forces())


def test_objects_inside_a_whole_frame_do_not_take_its_place(tmp_path):
    from ase.io import read, write
    from ase.io.ulm import ulmopen

    from optbench.engines.molecular.catlearn_arm import _whole_frames

    rng = np.random.default_rng(1)
    path = tmp_path / "evaluated_structures.traj"
    write(path, [Atoms("H20", positions=rng.normal(size=(20, 3))) for _ in range(5)], format="traj")
    data = bytearray(path.read_bytes())
    with ulmopen(path) as items:
        lengths = [int(offset) for offset in items._offsets]
    ends = [at + 8 + int.from_bytes(data[at : at + 8], "little") for at in lengths]
    # Two objects in the positions of frame 0. The table that moves behind an item 2
    # takes the 336 bytes after them, up to where frame 1 begins.
    behind = range(ends[0], ends[0] + 8)
    at = next(at for at in range(216, 696, 8) if at + len(_object_run(at, 2)) in behind)
    pair = _object_run(at, 2)[:-336]
    data[at : at + len(pair)] = pair
    path.write_bytes(data)
    whole = read(path, index=":", format="traj")
    for count in (5, 4, 3, 2):
        path.write_bytes(data[: ends[count - 1]])
        found = _whole_frames(path)
        assert len(found) == count, count
        for kept, frame in zip(found, whole):
            assert kept.positions.tobytes() == frame.positions.tobytes(), count


@needs("catlearn")
def test_catlearn_returns_a_row_on_the_analytical_saddle(tmp_path, monkeypatch):
    from optbench.engines.molecular import catlearn_arm
    from molecular_fixture import RadialSaddle

    monkeypatch.setattr(catlearn_arm, "WALL_S", 15)
    reactant, product = _pair()
    row = catlearn_arm.run_catlearn(
        reactant,
        product,
        RadialSaddle(),
        0,
        1,
        1,
        tmp_path,
        "baker",
    )
    assert row["wall_s"] is not None
    assert row["force_calls"] is not None
    assert row["fmax_eV_A"] is not None
    assert row["library"] == "catlearn"


def test_gpridge_command_uses_the_protocol_force_wall_threads_and_seed(tmp_path, monkeypatch):
    types = tmp_path / "environment.types.dat"
    types.write_text("0 1 0 0\n1 1 0 0\n")
    for panel, iterations in (("baker", "1000"), ("birkholz", "200")):
        argv = band_command(
            "gprn",
            tmp_path / "reactant.con",
            tmp_path / "product.con",
            "model.pt2",
            0,
            1,
            3,
            tmp_path,
            panel,
        )
        assert argv[argv.index("--converged-force") + 1] == "0.0514"
        assert argv[argv.index("--max-wall-seconds") + 1] == str(WALL_S)
        assert argv[argv.index("--linalg-threads") + 1] == "1"
        assert argv[argv.index("--kernel-threads") + 1] == "1"
        assert argv[argv.index("--seed") + 1] == "3"
        assert argv[argv.index("--max-iterations") + 1] == iterations
        assert argv[argv.index("--climbing-image") + 1] == "true"
        assert argv[argv.index("--neb-band-engine") + 1] == "rg-lbfgs"
        assert "dest-lbfgs" not in argv
        assert "0.1" not in argv
        assert "0.0514221" not in argv
        if panel == "birkholz":
            assert argv[argv.index("--gp-environment-types") + 1] == str(types)
        else:
            assert "--gp-environment-types" not in argv
    dimer = dimer_command(
        "gprd",
        "model.pt2",
        0,
        1,
        tmp_path,
        tmp_path / "saddle",
        tmp_path / "params.bin",
        tmp_path / "obs-archive",
        120.0,
        3,
    )
    assert dimer[dimer.index("--pos") + 1] == str(tmp_path / "saddle" / "pos.con")
    assert dimer[dimer.index("--orient") + 1] == str(tmp_path / "saddle" / "direction.dat")
    assert dimer[dimer.index("--config") + 1] == str(tmp_path / "params.bin")
    assert dimer[dimer.index("--gp-seed-archive") + 1] == str(tmp_path / "obs-archive")
    assert dimer[dimer.index("--gp-seed-noise") + 1] == "archive"
    assert dimer[dimer.index("--gp-hssvd") + 1] == "false"
    assert dimer[dimer.index("--gp-learn-noise") + 1] == "false"
    assert dimer[dimer.index("--linalg-threads") + 1] == "1"
    assert dimer[dimer.index("--kernel-threads") + 1] == "1"
    assert dimer[dimer.index("--max-wall-seconds") + 1] == "120.000000"
    assert dimer[dimer.index("--gp-environment-types") + 1] == str(types)
    assert "--dimer-energy-floor" not in dimer
    assert "0.0514221" not in dimer
    assert "0.1" not in dimer
    monkeypatch.setattr("optbench.engines.molecular.gpridge_arm.locate_gprd", lambda: None)
    assert "gprd" in birkholz_blockers()
    reactant, product = _pair()
    row = run_gpridge(reactant, product, object(), 0, 1, 3, tmp_path, "birkholz")
    assert row["accepted"] is False
    assert "gprd" in row["stop_reason"]
    assert "0.1" not in row["stop_reason"]
    assert "band-only" not in row["stop_reason"] or "not reported" in row["stop_reason"]


def _still_runs(pid: int) -> bool:
    """True while the process executes.

    A killed process stays in the table as a zombie until its parent, or the
    first process of the container, collects it.
    """
    try:
        stat = Path(f"/proc/{pid}/stat").read_text()
    except (FileNotFoundError, ProcessLookupError):
        return False
    return stat.rpartition(")")[2].split()[0] not in ("Z", "X")


def test_wall_kills_the_child_process_group(tmp_path):
    pidfile = tmp_path / "grandchild.pid"
    script = tmp_path / "sleep.py"
    script.write_text(
        "import os, time\n"
        "from pathlib import Path\n"
        "pid = os.fork()\n"
        "if pid == 0:\n"
        "    Path(os.environ['PIDFILE']).write_text(str(os.getpid()))\n"
        "    time.sleep(30)\n"
        "else:\n"
        "    time.sleep(30)\n"
    )
    env = os.environ.copy()
    env["PIDFILE"] = str(pidfile)
    started = time.monotonic()
    code, _stdout, _stderr, timed_out = run_bounded(
        [os.environ.get("OPTBENCH_PYTHON", "python3"), str(script)],
        tmp_path,
        env,
        1,
    )
    elapsed = time.monotonic() - started
    assert timed_out is True
    assert code is None
    assert elapsed < 8
    assert pidfile.is_file()
    grandchild = int(pidfile.read_text())
    time.sleep(0.2)
    if _still_runs(grandchild):
        os.kill(grandchild, 9)
        raise AssertionError("the grandchild was still alive after the group kill")


def test_wall_kills_a_descendant_that_left_the_group(tmp_path):
    pidfile = tmp_path / "setsid.pid"
    script = tmp_path / "setsid_sleep.py"
    script.write_text(
        "import os, time\n"
        "from pathlib import Path\n"
        "pid = os.fork()\n"
        "if pid == 0:\n"
        "    os.setsid()\n"
        "    Path(os.environ['PIDFILE']).write_text(str(os.getpid()))\n"
        "    time.sleep(30)\n"
        "else:\n"
        "    time.sleep(30)\n"
    )
    env = os.environ.copy()
    env["PIDFILE"] = str(pidfile)
    code, _stdout, _stderr, timed_out = run_bounded(
        [os.environ.get("OPTBENCH_PYTHON", "python3"), str(script)],
        tmp_path,
        env,
        1,
    )
    assert timed_out is True
    assert code is None
    assert pidfile.is_file()
    descendant = int(pidfile.read_text())
    time.sleep(0.2)
    if _still_runs(descendant):
        os.kill(descendant, 9)
        raise AssertionError("a setsid descendant was still alive after the wall")


def test_wall_replaces_a_split_multibyte_utf8_sequence(tmp_path):
    script = tmp_path / "split_utf8.py"
    script.write_text(
        "import sys, time\n"
        "sys.stdout.buffer.write(b'Oracle calls (to convergence): 7\\n\\xc3')\n"
        "sys.stdout.buffer.flush()\n"
        "time.sleep(30)\n"
    )
    code, stdout, stderr, timed_out = run_bounded(
        [os.environ.get("OPTBENCH_PYTHON", "python3"), str(script)],
        tmp_path,
        os.environ.copy(),
        1,
    )
    assert timed_out is True
    assert code is None
    assert stdout == "Oracle calls (to convergence): 7\n\ufffd"
    assert stderr == ""


def test_optim_build_pins_the_public_tarball():
    from molecular_fixture import load_builder

    built = load_builder("optim-molecular", "build_optim.py")
    CMAKE_FLAGS = built.CMAKE_FLAGS
    FORTRAN_FLAGS = built.FORTRAN_FLAGS
    SOURCE_BYTES = built.SOURCE_BYTES
    SOURCE_SHA256 = built.SOURCE_SHA256
    SOURCE_URL = built.SOURCE_URL
    compiler_env = built.compiler_env

    assert SOURCE_URL == "https://www-wales.ch.cam.ac.uk/svn.tar.bz2"
    assert SOURCE_BYTES == 122840760
    assert SOURCE_SHA256 == (
        "4903b8ee817716e3d9ceb760fa4a651326e6618f98ae9d5cb5933a3f582d3183"
    )
    assert "-DWITH_ALIGN=OFF" in CMAKE_FLAGS
    assert "-DWITH_OPENMP=OFF" in CMAKE_FLAGS
    assert "-DCMAKE_C_COMPILER=gcc" in CMAKE_FLAGS
    assert "-DCMAKE_CXX_COMPILER=g++" in CMAKE_FLAGS
    assert "-DCMAKE_Fortran_COMPILER=gfortran" in CMAKE_FLAGS
    assert "-fallow-argument-mismatch" in FORTRAN_FLAGS
    env = compiler_env()
    assert Path(env["CC"]).name == "gcc"
    assert Path(env["CXX"]).name == "g++"
    assert Path(env["FC"]).name == "gfortran"



def test_lbfgs_curvature_guard_is_idempotent(tmp_path):
    from molecular_fixture import load_builder

    built = load_builder("optim-molecular", "build_optim.py")
    guard_vanished_lbfgs_curvature = built.guard_vanished_lbfgs_curvature

    source = tmp_path / "NEB"
    source.mkdir()
    path = source / "lbfgs.F90"
    path.write_text("               DIAG=YS/YY\n")
    guard_vanished_lbfgs_curvature(tmp_path)
    guarded = path.read_text()
    assert "ABS(YY).LT.1.0D-20" in guarded
    assert guarded.count("DIAG=YS/YY") == 1
    guard_vanished_lbfgs_curvature(tmp_path)
    assert path.read_text() == guarded


def test_the_newneb_rms_patch_covers_both_calls_and_is_idempotent(tmp_path):
    import pytest

    from molecular_fixture import load_builder

    built = load_builder("optim-molecular", "build_optim.py")
    stop_newneb_band_on_its_rms = built.stop_newneb_band_on_its_rms

    call = "CALL NEWNEB(.FALSE.,DCOORDS,EINITIAL,Q,EFINAL,FIN,.TRUE.,SBOX,FBOX)\n"
    path = tmp_path / "OPTIM.F90"
    path.write_text(f"              {call}      ELSE\n         {call}")
    stop_newneb_band_on_its_rms(tmp_path)
    patched = path.read_text()
    assert patched == (
        f"              RMSTOL=RMSTOLNN\n              {call}"
        f"      ELSE\n         RMSTOL=RMSTOLNN\n         {call}"
    )
    stop_newneb_band_on_its_rms(tmp_path)
    assert path.read_text() == patched
    path.write_text("      ELSE\n")
    with pytest.raises(RuntimeError, match="no NEWNEB call"):
        stop_newneb_band_on_its_rms(tmp_path)


def test_optim_band_stops_on_the_rms_written_after_newneb(tmp_path, monkeypatch):
    import pytest

    from optbench.engines.molecular import optim_arm

    binary = os.environ.get("OPTIM_BIN", "")
    if not binary or not optim_arm.ase_relay_binary(Path(binary)):
        pytest.skip("OPTIM_BIN is not an ASE OPTIM executable")
    reactant = Atoms("H3", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 1.0, 0.0]])
    product = Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.4, 0.0], [0.0, 1.0, 0.0]])
    steps = {}
    # The library default is 0.01, so one stop is looser and the other is tighter.
    for token in ("0.02", "0.005"):
        monkeypatch.setattr(optim_arm, "rms_token", lambda n_atoms, token=token: token)
        work = tmp_path / token
        optim_arm.search(
            reactant,
            product,
            _MiddleAtom(),
            0,
            1,
            3,
            work,
            "baker",
            backend="radial",
            model="radial",
            iterations=1000,
        )
        summary = re.search(
            r"Double-ended search iterations= (\d+) RMS= *([0-9.]+)",
            (work / "optim.out").read_text(),
        )
        steps[token] = int(summary.group(1))
        assert steps[token] < 1000, token
        # OPTIM prints the RMS to four decimals.
        assert float(summary.group(2)) <= float(token) + 5e-5, token
    assert steps["0.02"] < steps["0.005"]


def test_dimer_parameters_use_the_protocol_force_and_the_written_cell(tmp_path):
    from ase.io import write

    frame = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]])
    frame.set_cell([30.0, 30.0, 30.0])
    frame.set_pbc(False)
    path = tmp_path / "reactant.con"
    write(path, frame, format="eon")
    parameters = dimer_parameters(path)
    assert parameters["problem"]["finalConvergenceForce"] == FMAX_EV_A
    assert parameters["problem"]["finalConvergenceForce"] != 0.0514221
    assert parameters["problem"]["convergenceForceNorm"] == "maxForceOnAtom"
    assert parameters["problem"]["dimerSep"] == 0.01
    assert parameters["problem"]["relaxation"]["convergence"]["force"] == 0.001
    cell = [30.0, 0.0, 0.0, 0.0, 30.0, 0.0, 0.0, 0.0, 30.0]
    assert np.allclose(parameters["cellDimensions"], cell)


class _Package(_MiddleAtom):
    def __init__(self, box=30.0):
        super().__init__()
        self.package = "model.pt2"
        self.box = box


def _fake_native(tmp_path):
    from ase.io import read, write

    class Native:
        def band_peak(self, band, template, destination):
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


def _band_frames(path: Path):
    from ase.io import write

    frames = []
    for value in (0.40, 0.74, 1.10):
        frame = Atoms("H2", positions=[[0.0, 0.0, 0.0], [value, 0.0, 0.0]])
        frame.set_cell([30.0, 30.0, 30.0])
        frame.set_pbc(False)
        frames.append(frame)
    write(path, frames, format="eon")


def test_baker_stays_a_climbing_image_band(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    def launch(argv, cwd, env, seconds):
        del env, seconds
        assert any(Path(part).name == "gprn" for part in argv)
        _band_frames(Path(cwd) / "band.con")
        return 0, " ".join(argv) + "\nOracle calls (to convergence): 4\n", "", False

    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: Path("gprn"))
    monkeypatch.setattr(gpridge_arm, "run_bounded", launch)
    reactant, product = _pair()
    row = run_gpridge(reactant, product, _Package(), 0, 1, 1, tmp_path, "baker")
    assert row["force_calls"] == 4
    assert "gprn return code 0" in row["stop_reason"]
    assert not (tmp_path / "saddle").exists()
    assert "--gp-environment-types" not in (tmp_path / "gprn.out").read_text()


def test_birkholz_scores_the_dimer_midpoint(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    launches = []

    def launch(argv, cwd, env, seconds):
        del env
        launches.append((list(argv), Path(cwd), seconds))
        names = [Path(part).name for part in argv]
        if "gprn" in names:
            _band_frames(Path(cwd) / "band.con")
            (Path(cwd) / "obs-archive").mkdir()
            return 0, "Max-energy image index: 1\nOracle calls (to convergence): 4\n", "", False
        return (
            0,
            "Oracle calls (dimer total): 7\n"
            "Final midpoint coordinates (2 atoms):\n"
            "0.0 0.0 0.0\n"
            "0.40 0.0 0.0\n"
            "End of final midpoint coordinates\n",
            "",
            False,
        )

    monkeypatch.setattr(gpridge_arm, "birkholz_blockers", lambda: "")
    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: Path("gprn"))
    monkeypatch.setattr(gpridge_arm, "locate_gprd", lambda: Path("gprd"))
    monkeypatch.setattr(
        gpridge_arm, "_energy_floor", lambda work, binary, capabilities=None: None
    )
    monkeypatch.setattr(gpridge_arm, "run_bounded", launch)
    monkeypatch.setattr(gpridge_arm, "_native_case", lambda: _fake_native(tmp_path))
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
    row = run_gpridge(reactant, product, _Package(), 0, 1, 4, tmp_path, "birkholz")
    assert row["accepted"] is False
    assert row["force_calls"] == 11
    assert "gprd return code 0" in row["stop_reason"]
    assert abs(float(row["fmax_eV_A"]) - 0.522784) < 1e-4
    assert len(launches) == 2
    dimer_argv, dimer_cwd, remaining = launches[1]
    assert Path(dimer_argv[dimer_argv.index("--pos") + 1]).parent == tmp_path / "saddle"
    assert dimer_cwd == tmp_path / "saddle"
    assert float(dimer_argv[dimer_argv.index("--max-wall-seconds") + 1]) == remaining
    assert remaining < WALL_S
    assert "--gp-environment-types" in dimer_argv
    assert (tmp_path / "saddle" / "pos.con").is_file()


def test_a_spent_band_wall_is_not_reported_as_gpridge(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    def launch(argv, cwd, env, seconds):
        del argv, env, seconds
        _band_frames(Path(cwd) / "band.con")
        return None, "Oracle calls (to convergence): 4\n", "", True

    monkeypatch.setattr(gpridge_arm, "birkholz_blockers", lambda: "")
    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: Path("gprn"))
    monkeypatch.setattr(gpridge_arm, "run_bounded", launch)
    def _types(work, reactant, product):
        del reactant, product
        dest = Path(work) / "environment.types.dat"
        dest.write_text("0 1 0 0\n")
        return dest

    monkeypatch.setattr(gpridge_arm, "write_environment_types", _types)
    reactant, product = _pair()
    row = run_gpridge(reactant, product, _Package(), 0, 1, 1, tmp_path, "birkholz")
    assert row["accepted"] is False
    assert row["force_calls"] == 4
    assert "wall ended before the Birkholz dimer" in row["stop_reason"]
    assert not (tmp_path / "saddle" / "gprd.log").exists()


def test_gpridge_refuses_a_missing_molecular_box(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    class Boxed:
        package = "model.pt2"

    monkeypatch.setattr(gpridge_arm, "locate_gprn", lambda: Path("gprn"))
    reactant, product = _pair()
    row = run_gpridge(reactant, product, Boxed(), 0, 1, 1, tmp_path, "baker")
    assert row["accepted"] is False
    assert "molecular_box" in row["stop_reason"]
    assert "25" not in row["stop_reason"]


def test_score_con_skips_a_forces_block_ase_rejects(tmp_path):
    from ase.io import write

    from optbench.engines.molecular.gpridge_arm import _score_con

    frames = []
    for value in (0.40, 0.55, 0.74, 0.95, 1.10):
        frame = Atoms("H2", positions=[[0.0, 0.0, 0.0], [value, 0.0, 0.0]])
        frame.set_cell([25.0, 25.0, 25.0])
        frame.set_pbc(False)
        frames.append(frame)
    path = tmp_path / "band.con"
    write(path, frames, format="eon")
    lines = path.read_text().splitlines()
    # One component and two atoms: the native parser consumes 2 + count lines.
    forces = [
        "Forces",
        "Forces of Component 1",
        "0.1 0.0 0.0",
        "0.2 0.0 0.0",
    ]
    rebuilt = []
    atoms_left = 0
    inserted = False
    for line in lines:
        rebuilt.append(line)
        if atoms_left:
            atoms_left -= 1
            if atoms_left == 0 and not inserted:
                rebuilt.extend(forces)
                inserted = True
        elif line.startswith("Coordinates of Component") and not inserted:
            atoms_left = 2
    path.write_text("\n".join(rebuilt) + "\n")
    from molecular_fixture import RadialSaddle

    chosen, _counter = _score_con(path, frames[0], RadialSaddle())
    assert abs(float(chosen.positions[1, 0]) - 0.74) < 1e-6


def test_gprd_capabilities_come_from_help_without_a_manifest(tmp_path, monkeypatch):
    from optbench.engines.molecular import gpridge_arm

    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    monkeypatch.setattr(gpridge_arm, "_runtime_manifest", lambda: {})
    _gprd_capabilities = gpridge_arm._gprd_capabilities
    binary = tmp_path / "gprd"
    binary.write_text(
        "#!/bin/sh\n"
        "echo '--dimer-energy-floor <EV>'\n"
        "echo '--oracle-stencil <PATH>'\n"
    )
    binary.chmod(0o755)
    capabilities = _gprd_capabilities(binary)
    assert capabilities["dimer_energy_floor"] is True
    assert capabilities["oracle_stencil"] is True


def test_engine_dir_names_the_built_uma_engine(tmp_path, monkeypatch):
    from optbench.engines.molecular.gpridge_arm import _engine_dir_argument

    engine = tmp_path.joinpath(
        "subprojects", "rgpot", "CppCore", "rgpot", "UmaPot"
    )
    engine.mkdir(parents=True)
    (engine / "libuma_engine.so").write_bytes(b"")
    monkeypatch.delenv("GPR_UMA_ENGINE", raising=False)
    monkeypatch.setenv("GPR_NATIVE_BUILD", str(tmp_path))
    assert _engine_dir_argument(tmp_path / "gprd") == ["--engine-dir", str(engine)]


def test_search_env_points_at_the_built_uma_engine(tmp_path, monkeypatch):
    from optbench.engines.molecular.gpridge_arm import _search_env

    engine = tmp_path.joinpath(
        "subprojects", "rgpot", "CppCore", "rgpot", "UmaPot"
    )
    engine.mkdir(parents=True)
    (engine / "libuma_engine.so").write_bytes(b"")
    monkeypatch.delenv("GPR_UMA_ENGINE", raising=False)
    monkeypatch.setenv("GPR_NATIVE_BUILD", str(tmp_path))
    env = _search_env()
    assert env["RGPOT_ENGINE_PATH"].split(":")[0] == str(engine)
    assert env["OMP_NUM_THREADS"] == "1"


def test_gpridge_reports_the_force_of_the_highest_interior_image(tmp_path):
    from ase.io import write

    from optbench.engines.molecular.gpridge_arm import _score_con

    reactant, _product = _pair()
    frames = []
    for x in (0.40, 0.55, 0.74, 0.95, 1.10):
        frame = Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]])
        frame.set_cell([25.0, 25.0, 25.0])
        frames.append(frame)
    path = tmp_path / "band.con"
    write(path, frames, format="eon")
    from molecular_fixture import RadialSaddle

    chosen, counter = _score_con(path, reactant, RadialSaddle())
    assert abs(float(chosen.positions[1, 0]) - 0.74) < 1e-6
    forces = np.asarray(counter.calc.results["forces"], dtype=float)
    assert float(np.linalg.norm(forces, axis=1).max()) < 1e-6


def test_eon_writes_the_package_box(tmp_path):
    from ase.io import read

    from optbench.engines.molecular.eon_arm import _write_geometries, package_box

    class Base:
        box = 30.0

    reactant, product = _pair()
    _write_geometries("neb", reactant, product, tmp_path, package_box(Base()))
    frame = read(tmp_path / "reactant.con", format="eon")
    assert np.allclose(frame.cell.lengths(), [30.0, 30.0, 30.0])
    _write_geometries("dimer", reactant, product, tmp_path, package_box(Base()))
    guess = read(tmp_path / "pos.con", format="eon")
    assert np.allclose(guess.cell.lengths(), [30.0, 30.0, 30.0])


@needs("torch")
def test_eon_and_gpridge_pass_explicit_ase_cell_and_io_options(tmp_path, monkeypatch):
    import ase.io
    from ase import Atoms as AseAtoms

    from molecular_fixture import RadialSaddle
    from optbench.engines.molecular.eon_arm import _write_geometries, run_eon_neb
    from optbench.engines.molecular.gpridge_arm import _write_endpoints

    seen = {"set_cell": [], "write": [], "read": []}
    real_set_cell = AseAtoms.set_cell
    real_write = ase.io.write
    real_read = ase.io.read

    def spy_set_cell(self, cell, *args, **kwargs):
        if isinstance(cell, list) and cell == [30.0, 30.0, 30.0]:
            seen["set_cell"].append(dict(kwargs))
        return real_set_cell(self, cell, *args, **kwargs)

    def spy_write(*args, **kwargs):
        seen["write"].append(dict(kwargs))
        return real_write(*args, **kwargs)

    def spy_read(*args, **kwargs):
        seen["read"].append(dict(kwargs))
        return real_read(*args, **kwargs)

    monkeypatch.setattr(AseAtoms, "set_cell", spy_set_cell)
    monkeypatch.setattr(ase.io, "write", spy_write)
    monkeypatch.setattr(ase.io, "read", spy_read)

    reactant, product = _pair()
    for sub in ("neb", "dimer", "gpr"):
        (tmp_path / sub).mkdir()
    _write_geometries("neb", reactant, product, tmp_path / "neb", 30.0)
    _write_geometries("dimer", reactant, product, tmp_path / "dimer", 30.0)
    _write_endpoints(reactant, product, tmp_path / "gpr", 30.0)
    assert len(seen["set_cell"]) == 5
    for kwargs in seen["set_cell"]:
        assert kwargs.get("scale_atoms") is False
        assert kwargs.get("apply_constraint") is False
    assert len(seen["write"]) == 5
    for kwargs in seen["write"]:
        assert kwargs.get("format") == "eon"
        assert kwargs.get("parallel") is False
        assert kwargs.get("append") is False

    class Base(RadialSaddle):
        package = "model.pt2"
        box = 30.0

    engine = tmp_path / "libuma_engine.so"
    engine.write_bytes(b"")
    monkeypatch.setenv("EON_ENGINE", str(engine))
    good = tmp_path / "good.con"
    saddle = reactant.copy()
    saddle.positions[1, 0] = 0.74
    real_set_cell(saddle, [30.0, 30.0, 30.0], scale_atoms=False, apply_constraint=False)
    saddle.set_pbc(False)
    real_write(good, saddle, format="eon", parallel=False, append=False)
    client = tmp_path / "client"
    client.write_text(
        f'#!/bin/sh\n'
        f'if [ "$1" = "--version" ]; then\n'
        f'  printf "%s\n" "3.9.0"\n'
        f'  exit 0\n'
        f'fi\n'
        f'cp "{good}" sp.con\nprintf "%s\n" "4 force_calls_neb" > results.dat\n'
    )
    client.chmod(0o755)
    monkeypatch.setenv("EON_CLIENT", str(client))
    seen["read"].clear()
    row = run_eon_neb(reactant, product, Base(), 0, 1, 1, tmp_path / "run", "baker")
    assert row["accepted"] is True
    assert len(seen["read"]) == 1
    assert seen["read"][0].get("index") == -1
    assert seen["read"][0].get("format") == "eon"
    assert seen["read"][0].get("parallel") is False


def test_eon_neb_superposes_the_product_on_the_reactant(tmp_path):
    from ase.io import read

    from optbench.engines.molecular.eon_arm import _write_geometries, aligned_product

    reactant = Atoms(
        "CNH",
        positions=[
            [0.360343, -0.270316, 0.0],
            [-0.612493, 0.331826, 0.0],
            [1.26739, -0.831935, 0.0],
        ],
    )
    product = Atoms(
        "CNH",
        positions=[
            [0.639208, 0.528434, 0.0],
            [-0.149671, -0.326002, 0.0],
            [-0.825583, -1.058777, 0.0],
        ],
    )
    before = product.get_positions().copy()
    aligned = aligned_product(reactant, product)
    assert np.allclose(product.get_positions(), before)
    start = reactant.get_positions()
    end = aligned.get_positions()
    assert np.allclose(start.mean(axis=0), end.mean(axis=0))
    assert np.allclose(
        np.linalg.norm(end[:, None] - end[None], axis=2),
        np.linalg.norm(before[:, None] - before[None], axis=2),
    )
    raw = np.sqrt(((start - before) ** 2).sum(axis=1).mean())
    fitted = np.sqrt(((start - end) ** 2).sum(axis=1).mean())
    assert fitted < raw
    _write_geometries("neb", reactant, product, tmp_path, 25.0)
    written = read(tmp_path / "product.con", format="eon").get_positions()
    assert np.allclose(written, end, atol=1e-8)
    kept = read(tmp_path / "reactant.con", format="eon").get_positions()
    assert np.allclose(kept, start, atol=1e-8)
    _write_geometries("dimer", reactant, product, tmp_path, 25.0)
    guess = read(tmp_path / "pos.con", format="eon").get_positions()
    assert np.allclose(guess, midpoint(reactant, product).get_positions(), atol=1e-8)


def test_a_wall_killed_optim_keeps_the_saved_oracle_calls(tmp_path, monkeypatch):
    from ase.io import write

    from optbench.engines.molecular import optim_arm
    from molecular_fixture import RadialSaddle

    reactant, product = _pair()
    band = tmp_path / "band.xyz"
    frames = []
    for x in np.linspace(0.40, 1.10, optim_arm.INTERIOR_IMAGES + 2):
        frames.append(Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]]))
    write(band, frames, format="xyz")
    monkeypatch.setattr(optim_arm, "WALL_S", 1)
    # The stand-in carries the relay name, so find_optim accepts it.
    saved_point = np.asarray(reactant.get_positions(), dtype="<f8").copy()
    saved_point[1, 0] = 0.40
    point_file = tmp_path / "saved-point.bin"
    point_file.write_bytes(saved_point.tobytes())
    write_point = f'cp "{point_file}" points1.out\n'
    start_file = tmp_path / "start-points"
    start_file.write_text(
        "".join(f" {x:20.10f}{y:20.10f}{z:20.10f}\n" for x, y, z in frames[8].get_positions())
    )
    write_start = f'cp "{start_file}" points\n'
    cases = {
        "saved": (
            f'cp "{band}" neb.xyz\n{write_point}echo 146 > "$OPTBENCH_ORACLE_LEDGER"\n',
            146,
            True,
        ),
        "unsaved": (f'cp "{band}" neb.xyz\n{write_point}', None, True),
        "unrefined": (f'cp "{band}" neb.xyz\necho 146 > "$OPTBENCH_ORACLE_LEDGER"\n', 146, False),
        "started": (
            f'cp "{band}" neb.xyz\n{write_start}echo 151 > "$OPTBENCH_ORACLE_LEDGER"\n',
            151,
            False,
        ),
        "stale": ("", None, False),
    }
    for name, (steps, expected, scored) in cases.items():
        binary = tmp_path / f"OPTIM_{name}"
        binary.write_text("#!/bin/sh\n# fmlip_relay.py\n" + steps + "exec sleep 30\n")
        binary.chmod(0o755)
        monkeypatch.setenv("OPTIM_BIN", str(binary))
        work = tmp_path / name
        work.mkdir()
        (work / "neb.xyz").write_text(band.read_text())
        (work / "oracle_calls.txt").write_text("999\n")
        row = optim_arm.search(
            reactant,
            product,
            RadialSaddle(),
            0,
            1,
            3,
            work,
            "baker",
            backend="radial",
            model="radial",
            iterations=8,
        )
        assert row["force_calls"] == expected, name
        assert row["wall_s"] is not None, name
        if scored:
            assert row["stop_reason"] == "OPTIM wall, scored points1.out", name
            assert row["fmax_eV_A"] is not None, name
        elif name in ("unrefined", "started"):
            assert "refined transition state" in row["stop_reason"], name
            assert row["fmax_eV_A"] is None, name
            assert row["accepted"] is False, name
        else:
            assert "wrote no neb.xyz" in row["stop_reason"], name


def test_a_rescore_error_keeps_the_optim_wall(tmp_path, monkeypatch):
    from ase.io import write

    from optbench.engines.molecular import optim_arm
    from molecular_fixture import RadialSaddle

    reactant, product = _pair()
    frames = [
        Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]])
        for x in np.linspace(0.40, 1.10, optim_arm.INTERIOR_IMAGES + 2)
    ]
    band = tmp_path / "band.xyz"
    write(band, frames, format="xyz")
    saved_point = np.asarray(reactant.get_positions(), dtype="<f8").copy()
    saved_point[1, 0] = 0.40
    point_file = tmp_path / "saved-point.bin"
    point_file.write_bytes(saved_point.tobytes())
    binary = tmp_path / "OPTIM"
    binary.write_text(
        "#!/bin/sh\n"
        "# fmlip_relay.py\n"
        f'cp "{band}" neb.xyz\n'
        f'cp "{point_file}" points1.out\n'
        'echo 20 > "$OPTBENCH_ORACLE_LEDGER"\n'
    )
    binary.chmod(0o755)
    monkeypatch.setenv("OPTIM_BIN", str(binary))

    class Boom(RadialSaddle):
        def calculate(self, atoms=None, properties=("energy",), system_changes=None):
            raise RuntimeError("rescore failed")

    work = tmp_path / "rescore"
    work.mkdir()
    row = optim_arm.search(
        reactant,
        product,
        Boom(),
        0,
        1,
        3,
        work,
        "baker",
        backend="radial",
        model="radial",
        iterations=8,
    )
    assert row["force_calls"] == 20
    assert row["wall_s"] is not None
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert "rescore failed" in row["stop_reason"]


def test_an_optim_exit_before_the_band_keeps_the_wall(tmp_path, monkeypatch):
    from optbench.engines.molecular import optim_arm
    from molecular_fixture import RadialSaddle

    reactant, product = _pair()
    binary = tmp_path / "OPTIM"
    binary.write_text(
        "#!/bin/sh\n# fmlip_relay.py\necho 7 > \"$OPTBENCH_ORACLE_LEDGER\"\nexit 3\n"
    )
    binary.chmod(0o755)
    monkeypatch.setenv("OPTIM_BIN", str(binary))
    row = optim_arm.search(
        reactant,
        product,
        RadialSaddle(),
        0,
        1,
        3,
        tmp_path / "exit",
        "baker",
        backend="radial",
        model="radial",
        iterations=8,
    )
    assert "wrote no neb.xyz (exit 3)" in row["stop_reason"]
    assert row["accepted"] is False
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 7
    assert row["wall_s"] is not None


def test_relay_count_survives_sigkill(tmp_path):
    import selectors
    import socket
    import struct
    import subprocess
    import sys

    ledger = tmp_path / "oracle_calls.txt"
    env = os.environ.copy()
    env["OPTBENCH_ORACLE_LEDGER"] = str(ledger)
    script = (
        Path(__file__).resolve().parents[1]
        / "optbench" / "engines" / "molecular" / "fmlip_relay.py"
    )
    proc = subprocess.Popen(
        [
            sys.executable,
            str(script),
            "--port",
            "0",
            "--backend",
            "radial",
            "--model",
            "radial",
            "--device",
            "cpu",
            "--e-to-ev",
            "1",
            "--l-to-ang",
            "1",
        ],
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    try:
        selector = selectors.DefaultSelector()
        selector.register(proc.stdout, selectors.EVENT_READ)
        if not selector.select(5):
            raise AssertionError(proc.stderr.read())
        ready = proc.stdout.readline()
        assert ready.startswith("READY ")
        client = socket.create_connection(("127.0.0.1", int(ready.split()[1])), timeout=5)
        natoms = 2
        payload = struct.pack("<i", 1)
        payload += struct.pack("<i", natoms)
        payload += struct.pack("<2i", 1, 1)
        payload += struct.pack("<6d", 0.0, 0.0, 0.0, 0.4, 0.0, 0.0)
        payload += struct.pack("<9d", *([0.0] * 9))
        payload += struct.pack("<3i", 0, 0, 0)
        payload += struct.pack("<i", 0)
        payload += struct.pack("<i", 0)
        payload += struct.pack("<i", 1)
        client.sendall(payload)
        status = struct.unpack("<i", _recv(client, 4))[0]
        assert status == 0
        assert ledger.read_text() == "1\n"
        os.kill(proc.pid, 9)
        proc.wait(timeout=5)
        client.close()
        assert ledger.read_text() == "1\n"
        assert "oracle_calls" not in proc.stderr.read()
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait(timeout=5)


def test_optim_ignores_a_torn_oracle_calls_line():
    from optbench.engines.molecular.optim_arm import _oracle_calls

    assert _oracle_calls("oracle_calls 12\noracle_calls \n") == 12
    assert _oracle_calls("oracle_calls 1x\n") is None
    assert _oracle_calls("ASE_INIT> relay\n") is None


def test_a_wall_kill_before_refinement_does_not_score_the_band(tmp_path, monkeypatch):
    from ase.io import write

    from optbench.engines.molecular import optim_arm
    from molecular_fixture import RadialSaddle

    reactant, product = _pair()
    width = optim_arm.INTERIOR_IMAGES + 2

    def band_at(peak):
        frames = []
        xs = [0.40 + 0.70 * index / (width - 1) for index in range(width)]
        xs[8] = peak
        for x in xs:
            frames.append(Atoms("H2", positions=[[0.0, 0.0, 0.0], [x, 0.0, 0.0]]))
        return frames

    earlier = tmp_path / "earlier.xyz"
    latest = tmp_path / "latest.xyz"
    stale = tmp_path / "stale.xyz"
    write(earlier, band_at(0.55), format="xyz")
    write(latest, band_at(0.74), format="xyz")
    write(stale, band_at(0.95), format="xyz")
    truncated = latest.read_text().splitlines()[:-3]
    monkeypatch.setattr(optim_arm, "WALL_S", 1)
    binary = tmp_path / "OPTIM_steps"
    binary.write_text(
        "#!/bin/sh\n# fmlip_relay.py\n"
        f'cp "{earlier}" neb.1.xyz\n'
        f'cp "{latest}" neb.2.xyz\n'
        f"cat > neb.3.xyz << 'END'\n" + "\n".join(truncated) + "\nEND\n"
        'echo 82 > "$OPTBENCH_ORACLE_LEDGER"\n'
        "echo oracle_calls 8 >&2\n"
        "exec sleep 30\n"
    )
    binary.chmod(0o755)
    monkeypatch.setenv("OPTIM_BIN", str(binary))
    work = tmp_path / "work"
    work.mkdir()
    (work / "neb.9.xyz").write_text(stale.read_text())
    row = optim_arm.search(
        reactant,
        product,
        RadialSaddle(),
        0,
        1,
        3,
        work,
        "baker",
        backend="radial",
        model="radial",
        iterations=8,
    )
    assert not (work / "neb.xyz").exists()
    assert not (work / "neb.9.xyz").exists()
    assert (work / "neb.2.xyz").is_file()
    assert row["accepted"] is False
    assert "refined transition state" in row["stop_reason"]
    assert row["fmax_eV_A"] is None
    assert row["force_calls"] == 82
    assert optim_arm._refined(work, reactant) is None


def test_real_optim_killed_during_the_band_keeps_whole_step_dumps(tmp_path, monkeypatch):
    import pytest
    from ase.io import read

    from optbench.engines.molecular import optim_arm

    binary = os.environ.get("OPTIM_BIN", "")
    if not binary or not optim_arm.ase_relay_binary(Path(binary)):
        pytest.skip("OPTIM_BIN is not an ASE OPTIM executable")
    width = optim_arm.INTERIOR_IMAGES + 2
    # A 5 s wall can fire before neb.xyz is written.
    monkeypatch.setattr(optim_arm, "WALL_S", 5)
    bands = {
        "h2": (
            Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]]),
            Atoms("H2", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]]),
        ),
        "h3": (
            Atoms("H3", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            Atoms("H3", positions=[[0.0, 0.0, 0.0], [1.1, 0.4, 0.0], [0.0, 1.0, 0.0]]),
        ),
    }
    for name, (reactant, product) in bands.items():
        work = tmp_path / name
        row = optim_arm.search(
            reactant,
            product,
            _MiddleAtom(),
            0,
            1,
            3,
            work,
            "baker",
            backend="radial",
            model="radial",
            iterations=optim_arm.MAX_ITERATIONS,
        )
        refined = optim_arm._refined(work, reactant)
        if refined is None:
            assert "refined transition state" in row["stop_reason"], name
            assert row["fmax_eV_A"] is None, name
        else:
            assert row["stop_reason"].startswith("OPTIM "), name
        assert row["force_calls"] == int((work / "oracle_calls.txt").read_text()), name
        dumps = optim_arm._step_dumps(work)
        lines = width * (len(reactant) + 2)
        whole = [
            dump
            for dump in dumps
            if dump.read_text().endswith("\n") and len(dump.read_text().splitlines()) == lines
        ]
        assert len(whole) >= 2, name
        assert len(read(str(whole[-1]), index=":", format="xyz")) == width, name
        assert whole[-1] in dumps[-2:], name
        assert _band_stays_finite(whole[-1]), name
        if refined is not None:
            surface = _MiddleAtom()
            surface.calculate(refined)
            from optbench.engines.molecular.protocol import atomic_fmax
            fresh = atomic_fmax(surface.results["forces"])
            assert row["fmax_eV_A"] == pytest.approx(fresh, abs=1e-9), name
        # A SIGKILL can cut the newest dump. A complete neb.xyz stays the band.
        newest = whole[-1]
        raw = newest.read_bytes()
        newest.write_text("\n".join(newest.read_text().splitlines()[:-2]) + "\n")
        final = work / "neb.xyz"
        if optim_arm._complete_band(final, len(reactant)):
            assert optim_arm._band_file(work, len(reactant)) == final, name
        else:
            assert optim_arm._band_file(work, len(reactant)) == whole[-2], name
        # A cut neb.xyz is not a band, so the latest whole step dump is kept.
        fallback = tmp_path / f"{name}-fallback"
        fallback.mkdir()
        earlier = fallback / "neb.4.xyz"
        earlier.write_bytes(raw)
        (fallback / "neb.5.xyz").write_bytes(raw[: len(raw) // 2])
        (fallback / "neb.xyz").write_bytes(raw[:80])
        assert not optim_arm._complete_band(fallback / "neb.5.xyz", len(reactant)), name
        assert not optim_arm._complete_band(fallback / "neb.xyz", len(reactant)), name
        assert optim_arm._band_file(fallback, len(reactant)) == earlier, name


def test_optim_odata_names_short_inputs_beside_the_band(tmp_path, monkeypatch):
    from optbench.engines.molecular import optim_arm

    seen = {}

    def _capture(argv, cwd, env, seconds):
        seen["odata"] = (Path(cwd) / "odata").read_text()
        return 1, "", "stopped", False

    binary = tmp_path / "OPTIM"
    binary.write_bytes(b"fmlip_relay.py")
    binary.chmod(0o755)
    monkeypatch.setenv("OPTIM_BIN", str(binary))
    monkeypatch.setattr(optim_arm, "run_bounded", _capture)
    deep = tmp_path / ("d" * 90)
    deep.mkdir()
    model = deep / "package.pt2"
    model.write_bytes(b"package")
    reactant, product = _pair()
    optim_arm.search(
        reactant,
        product,
        object(),
        0,
        1,
        1,
        deep,
        "baker",
        backend="uma",
        model=str(model),
        iterations=2,
    )
    tokens = seen["odata"].splitlines()[0].split()
    assert tokens[1] == "reactant.xyz"
    assert tokens[2] == "./python"
    assert tokens[3] == "softwarewales"
    assert tokens[5] == "model.pt2"
    assert (deep / "model.pt2").is_symlink()
    launcher = deep / "python"
    assert not launcher.is_symlink()
    assert launcher.read_text().startswith("#!/bin/sh\nexec ")


def test_h2h_arms_and_protocol_pass_explicit_apply_constraint_on_set_positions():
    """Every set_positions call in protocol and competitor arms names apply_constraint=False."""
    import ast
    from ase import Atoms as AseAtoms
    from ase.calculators.calculator import Calculator, all_changes
    from ase.constraints import FixAtoms

    from optbench.engines.molecular.protocol import hessian_and_frequencies, midpoint

    repo_root = Path(__file__).resolve().parents[1]
    modules = (
        "protocol.py",
        "arms.py",
        "catlearn_arm.py",
        "eon_arm.py",
        "gpridge_arm.py",
        "optim_arm.py",
    )
    found = 0
    for name in modules:
        path = repo_root / "optbench" / "engines" / "molecular" / name
        tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
        for node in ast.walk(tree):
            if (
                isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "set_positions"
            ):
                found += 1
                kw = {item.arg: item.value for item in node.keywords}
                assert "apply_constraint" in kw, f"{name}:{node.lineno} omits apply_constraint"
                assert isinstance(kw["apply_constraint"], ast.Constant)
                assert kw["apply_constraint"].value is False
    assert found >= 15

    reactant = AseAtoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]])
    reactant.set_constraint(FixAtoms(indices=[0, 1]))
    product = AseAtoms("H2", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
    mid = midpoint(reactant, product)
    assert np.allclose(mid.get_positions(), [[0.0, 0.0, 0.0], [0.75, 0.0, 0.0]])

    seen_positions = []

    class _Recorder(Calculator):
        implemented_properties = ["energy", "forces"]

        def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            seen_positions.append(atoms.get_positions().copy())
            self.results = {"energy": 0.0, "forces": np.zeros((len(atoms), 3))}

    origin = np.array([[0.0, 0.0, 0.0], [0.74, 0.0, 0.0]])
    saddle = AseAtoms("H2", positions=origin.copy())
    saddle.set_constraint(FixAtoms(indices=[0, 1]))
    saddle.calc = _Recorder()
    hessian_and_frequencies(saddle)
    assert len(seen_positions) == 12
    assert all(not np.allclose(pos, origin) for pos in seen_positions)
    assert np.allclose(saddle.get_positions(), origin)
