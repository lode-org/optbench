"""eOn client gate, serial child on one CPU, and the wall-killed cell."""

import fcntl
import os
import re
import signal
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pytest
from ase import Atoms
from ase.io import read, write

from molecular_fixture import RadialSaddle, needs
from optbench.engines.molecular.eon_arm import (
    eon_engine,
    eon_env,
    eon_ini,
    eon_version,
    last_whole_frame,
    one_cpu,
    run_eon_dimer,
    run_eon_neb,
)
from optbench.engines.molecular.protocol import FMAX_EV_A

ROOT = Path(__file__).resolve().parents[1]
RUNNERS = {"neb": run_eon_neb, "dimer": run_eon_dimer}
MOVIES = {"neb": "neb_maximage.con", "dimer": "climb.con"}


def _pair():
    reactant = Atoms("H2", positions=[[0.0, 0.0, 0.0], [0.4, 0.0, 0.0]])
    product = Atoms("H2", positions=[[0.0, 0.0, 0.0], [1.1, 0.0, 0.0]])
    return reactant, product


def _frames(path: Path) -> str:
    """A reactant frame, then the RadialSaddle saddle at 0.74 A.

    eOn ends every line with a newline. ASE leaves it off the last line.
    """
    frames = []
    for separation in (0.4, 0.74):
        frame = Atoms("H2", positions=[[5.0, 5.0, 5.0], [5.0 + separation, 5.0, 5.0]])
        frame.set_cell([25.0, 25.0, 25.0], scale_atoms=False, apply_constraint=False)
        frame.set_pbc(False)
        frames.append(frame)
    write(path, frames, format="eon", parallel=False, append=False)
    text = path.read_text().rstrip("\n") + "\n"
    path.write_text(text)
    return text


def _client(tmp_path: Path, version: str, body: str) -> Path:
    script = tmp_path / "eonclient"
    script.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "--version" ]; then\n'
        f"  printf '%s\\ncompiled today\\n' '{version}'\n"
        "  exit 0\n"
        "fi\n"
        "grep Cpus_allowed_list /proc/self/status | cut -f2 > cpus.txt\n" + body
    )
    script.chmod(0o755)
    return script


def _cell(tmp_path: Path, monkeypatch, client: Path):
    engine = tmp_path / "libuma_engine.so"
    engine.write_bytes(b"")
    monkeypatch.setenv("EON_CLIENT", str(client))
    monkeypatch.setenv("EON_ENGINE", str(engine))
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    base = RadialSaddle()
    base.box = 25.0
    base.package = str(tmp_path / "model.pt2")
    return base


def test_eon_version_reads_the_release_and_old_clients_are_refused(tmp_path, monkeypatch):
    new = _client(tmp_path, "3.9.0 (05c0205d)", "")
    assert eon_version(new) == (3, 9, 0)
    old = _client(tmp_path, "3.5.0 (1a2b3c4d)", "touch ran.txt\n")
    base = _cell(tmp_path, monkeypatch, old)
    reactant, product = _pair()
    for job, runner in RUNNERS.items():
        work = tmp_path / job
        row = runner(reactant, product, base, 0, 1, 1, work, "baker")
        assert row["accepted"] is False
        assert row["force_calls"] is None
        assert "eonclient 3.5.0" in row["stop_reason"]
        assert "3.7.0" in row["stop_reason"]
        assert not (work / "ran.txt").exists()
    blank = _client(tmp_path, "eOn client", "")
    with pytest.raises(RuntimeError, match="printed no release"):
        eon_version(blank)


def test_eon_ini_is_serial_and_writes_movies_every_iteration():
    for job in ("neb", "dimer"):
        text = eon_ini(job, "/model.pt2", 0, 1, "/engine.so", 3)
        main = text.split("[Main]", 1)[1].split("\n[", 1)[0]
        assert "random_seed = 3\n" in main
        assert "parallel = false\n" in main
        assert "single_threaded_client = true\n" in main
        assert "remove_net_force = true\n" in main
        assert text.count("parallel = false") == 1
        assert text.endswith("[Debug]\nwrite_movies = true\nwrite_movies_interval = 1\n")
        assert f"converged_force = {FMAX_EV_A}" in text
        assert "convergence_metric = max_atom" in text
        assert text.count("ew_trigger = 10.0\n") == (job == "neb")
        assert text.count("climbing_image_band_slack = 10.0\n") == (job == "neb")


@needs("torch")
def test_client_env_has_one_thread_and_the_torch_libraries(monkeypatch):
    import torch

    monkeypatch.setenv("LD_LIBRARY_PATH", "/elsewhere")
    env = eon_env()
    torch_lib = Path(torch.__file__).resolve().parent / "lib"
    assert env["LD_LIBRARY_PATH"] == f"{torch_lib}:/elsewhere"
    assert (torch_lib / "libtorch.so").is_file()
    assert env["OMP_NUM_THREADS"] == "1"


def test_one_cpu_skips_a_held_cpu_and_restores_the_mask(tmp_path, monkeypatch):
    mask = os.sched_getaffinity(0)
    if len(mask) < 2:
        pytest.skip("one CPU in the mask")
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    folder = tmp_path / f"optbench-eon-cpus-{os.getuid()}"
    folder.mkdir()
    held = min(mask)
    handle = os.open(folder / f"{held}.lock", os.O_CREAT | os.O_RDWR, 0o600)
    fcntl.flock(handle, fcntl.LOCK_EX)
    try:
        with one_cpu():
            (cpu,) = os.sched_getaffinity(0)
            assert cpu != held
            assert cpu in mask
    finally:
        os.close(handle)
    assert os.sched_getaffinity(0) == mask


_CELL = """
from pathlib import Path
from ase import Atoms
from molecular_fixture import RadialSaddle
from optbench.engines.molecular.eon_arm import run_eon_dimer
base = RadialSaddle()
base.box, base.package = 25.0, "model.pt2"
pair = [Atoms("H2", positions=[[0, 0, 0], [x, 0, 0]]) for x in (0.4, 1.1)]
run_eon_dimer(*pair, base, 0, 1, 1, Path("dimer"), "baker")
"""


@needs("torch")
def test_a_client_that_outlives_its_parent_keeps_the_cpu_lock(tmp_path):
    client = _client(tmp_path, "3.9.0 (05c0205d)", "echo $$ > client.pid\nexec sleep 40\n")
    (tmp_path / "libuma_engine.so").write_bytes(b"")
    env = dict(
        os.environ,
        EON_CLIENT=str(client),
        EON_ENGINE=str(tmp_path / "libuma_engine.so"),
        PYTHONPATH=os.pathsep.join(
            [str(ROOT), str(ROOT / "tests"), os.environ.get("PYTHONPATH", "")]
        ),
        TMPDIR=str(tmp_path),
    )
    parent = subprocess.Popen([sys.executable, "-c", _CELL], cwd=tmp_path, env=env)
    pid = tmp_path / "dimer" / "client.pid"
    deadline = time.monotonic() + 40.0
    while not (pid.is_file() and pid.read_text().strip()):
        assert parent.poll() is None and time.monotonic() < deadline
        time.sleep(0.05)
    parent.kill()
    parent.wait()
    cpu = (tmp_path / "dimer" / "cpus.txt").read_text().strip()
    handle = os.open(tmp_path / f"optbench-eon-cpus-{os.getuid()}" / f"{cpu}.lock", os.O_RDWR)
    try:
        try:
            with pytest.raises(BlockingIOError):
                fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        finally:
            os.kill(int(pid.read_text()), signal.SIGKILL)
        fcntl.flock(handle, fcntl.LOCK_EX)
    finally:
        os.close(handle)


def test_dimer_mode_rows_are_the_displacements_of_the_pos_con_atoms(tmp_path):
    from optbench.engines.molecular.eon_arm import _write_geometries

    symbols = "CHHCHCHCHCH"
    rng = np.random.default_rng(5)
    reactant = Atoms(symbols, positions=rng.uniform(5.0, 15.0, (len(symbols), 3)))
    product = reactant.copy()
    product.positions += rng.uniform(-2.0, 2.0, (len(symbols), 3))
    _write_geometries("dimer", reactant, product, tmp_path, 25.0)

    text = (tmp_path / "pos.con").read_text()
    ids = [int(line.split()[4]) for line in text.splitlines() if len(line.split()) == 5]
    assert ids == list(range(len(symbols)))
    guess = read(tmp_path / "pos.con", index=-1, format="eon", parallel=False)
    assert str(guess.symbols) != str(reactant.symbols)
    mode = np.loadtxt(tmp_path / "direction.dat")
    assert mode.shape == guess.positions.shape
    # An atom starts at the midpoint, so half of its row leads to its endpoints.
    for sign, end in ((-0.5, reactant), (0.5, product)):
        moved = guess.positions + sign * mode
        gaps = np.linalg.norm(moved[:, None] - end.positions[None], axis=2)
        nearest = gaps.argmin(axis=1)
        assert gaps.min(axis=1).max() < 1e-12
        assert sorted(nearest) == list(range(len(symbols)))
        assert [end.symbols[atom] for atom in nearest] == list(guess.symbols)




@needs("torch")
@pytest.mark.parametrize("job", ["neb", "dimer"])
def test_wall_killed_cell_scores_the_last_whole_movie_frame(tmp_path, monkeypatch, job):
    frames = _frames(tmp_path / "frames.con")
    movie = MOVIES[job]
    cut = "".join(frames.splitlines(keepends=True)[:12])
    (tmp_path / "cut.con").write_text(cut)
    body = f"cat {tmp_path / 'frames.con'} {tmp_path / 'cut.con'} > {movie}\nsleep 30\n"
    base = _cell(tmp_path, monkeypatch, _client(tmp_path, "3.9.0 (05c0205d)", body))
    monkeypatch.setattr("optbench.engines.molecular.eon_arm.WALL_S", 2)
    reactant, product = _pair()
    work = tmp_path / job
    row = RUNNERS[job](reactant, product, base, 0, 1, 1, work, "baker")
    assert row["stop_reason"] == "eOn wall"
    assert 2.0 <= row["wall_s"] < 20.0
    assert row["force_calls"] is None
    assert row["fmax_eV_A"] < FMAX_EV_A
    assert row["accepted"] is True
    assert row["validation_calls"] > 0
    assert (work / "cpus.txt").read_text().strip().isdigit()
    assert not (work / "results.dat").exists()


@needs("torch")
def test_wall_without_a_counter_scores_the_movie_over_a_final_saddle(tmp_path, monkeypatch):
    frames = _frames(tmp_path / "frames.con")
    (tmp_path / "start.con").write_text("".join(frames.splitlines(keepends=True)[:13]))
    body = (
        f"cp {tmp_path / 'start.con'} sp.con\n"
        f"cp {tmp_path / 'frames.con'} neb_maximage.con\n"
        "sleep 30\n"
    )
    base = _cell(tmp_path, monkeypatch, _client(tmp_path, "3.9.0 (05c0205d)", body))
    monkeypatch.setattr("optbench.engines.molecular.eon_arm.WALL_S", 2)
    reactant, product = _pair()
    row = run_eon_neb(reactant, product, base, 0, 1, 1, tmp_path / "neb", "baker")
    assert row["stop_reason"] == "eOn wall"
    assert row["force_calls"] is None
    assert row["accepted"] is True


@needs("torch")
def test_wall_killed_cell_without_geometry_is_an_eon_wall(tmp_path, monkeypatch):
    base = _cell(tmp_path, monkeypatch, _client(tmp_path, "3.9.0 (05c0205d)", "sleep 30\n"))
    monkeypatch.setattr("optbench.engines.molecular.eon_arm.WALL_S", 2)
    reactant, product = _pair()
    row = run_eon_neb(reactant, product, base, 0, 1, 1, tmp_path / "neb", "baker")
    assert row["stop_reason"] == "eOn wall"
    assert row["accepted"] is False
    assert 2.0 <= row["wall_s"] < 20.0
    assert row["force_calls"] is None
    assert row["fmax_eV_A"] is None


@needs("torch")
def test_finished_cell_without_a_counter_is_refused_and_not_a_wall(tmp_path, monkeypatch):
    _frames(tmp_path / "frames.con")
    body = f"cp {tmp_path / 'frames.con'} neb_maximage.con\nexit 0\n"
    base = _cell(tmp_path, monkeypatch, _client(tmp_path, "3.9.0 (05c0205d)", body))
    reactant, product = _pair()
    row = run_eon_neb(reactant, product, base, 0, 1, 1, tmp_path / "neb", "baker")
    assert "force_calls_neb" in row["stop_reason"]
    assert row["force_calls"] is None
    assert row["wall_s"] is not None
    assert row["accepted"] is False


@needs("torch")
def test_a_failed_eon_cell_keeps_the_calls_it_spent(tmp_path, monkeypatch):
    body = "printf '12 force_calls_neb\\n' > results.dat\nexit 1\n"
    base = _cell(tmp_path, monkeypatch, _client(tmp_path, "3.9.0 (05c0205d)", body))
    reactant, product = _pair()
    row = run_eon_neb(reactant, product, base, 0, 1, 1, tmp_path / "neb", "baker")
    assert row["accepted"] is False
    assert row["force_calls"] == 12
    assert row["wall_s"] is not None
    assert "eOn wrote no sp.con" in row["stop_reason"]


@needs("torch")
def test_finished_cell_keeps_the_search_counter_and_the_final_saddle(tmp_path, monkeypatch):
    frames = _frames(tmp_path / "frames.con")
    saddle = "".join(frames.splitlines(keepends=True)[13:])
    (tmp_path / "saddle.con").write_text(saddle)
    body = (
        f"cp {tmp_path / 'saddle.con'} saddle.con\n"
        "printf '30 total_force_calls\\n28 force_calls_saddle\\n' > results.dat\n"
    )
    base = _cell(tmp_path, monkeypatch, _client(tmp_path, "3.9.0 (05c0205d)", body))
    reactant, product = _pair()
    work = tmp_path / "dimer"
    work.mkdir()
    (work / "climb.con").write_text("stale\n")
    row = run_eon_dimer(reactant, product, base, 0, 1, 1, work, "baker")
    assert row["stop_reason"] == "eOn return code 0"
    assert row["force_calls"] == 28
    assert row["accepted"] is True
    assert not (work / "climb.con").exists()


def test_last_whole_frame_refuses_a_movie_without_a_whole_frame(tmp_path):
    frames = _frames(tmp_path / "frames.con")
    lines = frames.splitlines(keepends=True)
    whole = tmp_path / "whole.con"
    whole.write_text("".join(lines[:-1]) + lines[-1].rstrip("\n"))
    first = last_whole_frame(whole)
    assert abs(first.positions[1, 0] - first.positions[0, 0] - 0.4) < 1e-6
    cut = tmp_path / "cut.con"
    cut.write_text("".join(lines[:10]))
    with pytest.raises(RuntimeError, match="no complete frame"):
        last_whole_frame(cut)


def test_a_cut_section_after_whole_coordinates_keeps_the_frame(tmp_path):
    lines = _frames(tmp_path / "frames.con").splitlines(keepends=True)
    forces = "H\nForces of Component 1\n0.0 0.0 0.0 0 1\n0.0 0.0 0.0 0 2\n"
    movie = tmp_path / "movie.con"
    movie.write_text("".join(lines[:13]) + forces + "".join(lines[13:]) + forces[:30])
    last = last_whole_frame(movie)
    assert abs(last.positions[1, 0] - last.positions[0, 0] - 0.74) < 1e-6


def test_the_engine_beside_the_installed_client_is_used(tmp_path, monkeypatch):
    client = tmp_path / "install" / "bin" / "eonclient"
    client.parent.mkdir(parents=True)
    client.write_text("#!/bin/sh\n")
    client.chmod(0o755)
    engine = tmp_path / "install" / "lib" / "libuma_engine.so"
    engine.parent.mkdir()
    engine.write_bytes(b"")
    monkeypatch.setenv("EON_CLIENT", str(client))
    monkeypatch.delenv("EON_ENGINE", raising=False)
    monkeypatch.delenv("GPR_NATIVE_BUILD", raising=False)
    assert eon_engine() == engine.resolve()


def test_eon_build_pins_the_release():
    from molecular_fixture import load_builder

    built = load_builder("eon-v3.9.0", "build_eon.py")
    CAPNP_VERSION = built.CAPNP_VERSION
    ENGINE = built.ENGINE
    EON_COMMIT = built.EON_COMMIT
    EON_TAG = built.EON_TAG
    INSTALLED_ENGINE = built.INSTALLED_ENGINE
    MESON_MIN = built.MESON_MIN
    MESON_OPTIONS = built.MESON_OPTIONS
    SOURCE_URL = built.SOURCE_URL
    TORCH_VERSION = built.TORCH_VERSION

    assert ENGINE == Path("subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so")
    assert INSTALLED_ENGINE == Path("lib/libuma_engine.so")
    assert SOURCE_URL == "https://github.com/TheochemUI/eOn.git"
    assert EON_TAG == "v3.9.0"
    assert EON_COMMIT == "05c0205de1918527d72c6ab01142cfbf013a75b1"
    assert CAPNP_VERSION == "1.4.0"
    assert TORCH_VERSION == "2.8.0"
    assert MESON_MIN == (1, 10, 0)
    assert "-Drgpot:with_uma=true" in MESON_OPTIONS
    assert "-Dwith_rgsafemath=enabled" in MESON_OPTIONS
    assert "-Dwith_mpi=disabled" in MESON_OPTIONS
    assert "-Dnative_arch=false" in MESON_OPTIONS
    assert "-Dfast_math=false" in MESON_OPTIONS


def test_rgpot_wrap_moves_to_3_8_0_with_the_patches_that_still_apply(tmp_path):
    from molecular_fixture import load_builder

    built = load_builder("eon-v3.9.0", "build_eon.py")
    EON_RGPOT_PATCHES = built.EON_RGPOT_PATCHES
    RGPOT_REVISION = built.RGPOT_REVISION
    RGPOT_SHIPPED = built.RGPOT_SHIPPED
    pin_rgpot = built.pin_rgpot

    wrap = tmp_path / "subprojects" / "rgpot.wrap"
    wrap.parent.mkdir()
    wrap.write_text(
        "[wrap-git]\n"
        "directory = rgpot\n"
        "url = https://github.com/OmniPotentRPC/rgpot.git\n"
        f"revision = {RGPOT_SHIPPED}\n"
        "depth = 1\n"
        f"diff_files = {', '.join(EON_RGPOT_PATCHES)}\n"
    )
    pin_rgpot(tmp_path)
    text = wrap.read_text()
    assert RGPOT_REVISION == "ebe4346d770cc1fa0b4ccfe2bfbfad20ed70232d"
    assert f"revision = {RGPOT_REVISION}\n" in text
    assert RGPOT_SHIPPED not in text
    assert "diff_files = rgpot-capnp-includes.patch, rgpot-windows-flang-rt.patch\n" in text
    assert "url = https://github.com/OmniPotentRPC/rgpot.git\n" in text
    with pytest.raises(RuntimeError, match="not the rgpot wrap"):
        pin_rgpot(tmp_path)


def test_rustc_older_than_1_89_selects_a_newer_rustup_toolchain():
    from molecular_fixture import load_builder

    built = load_builder("eon-v3.9.0", "build_eon.py")
    RUSTC_MIN = built.RUSTC_MIN
    choose_rust_toolchain = built.choose_rust_toolchain
    parse_rustup_toolchains = built.parse_rustup_toolchains

    listed = parse_rustup_toolchains(
        "stable-x86_64-unknown-linux-gnu (active, default)\n"
        "1.83.0-x86_64-unknown-linux-gnu\n"
        "1.89.0-x86_64-unknown-linux-gnu\n"
    )
    assert RUSTC_MIN == (1, 89, 0)
    assert listed == [((1, 83, 0), "1.83.0"), ((1, 89, 0), "1.89.0")]
    assert choose_rust_toolchain((1, 88, 0), listed) == "1.89.0"
    assert choose_rust_toolchain((1, 89, 0), listed) is None
    assert choose_rust_toolchain(None, listed[:1]) is None


def test_rustup_installs_1_89_when_no_rustc_is_new_enough(tmp_path):
    from molecular_fixture import load_builder

    require_rustc = load_builder("eon-v3.9.0", "build_eon.py").require_rustc

    log = tmp_path / "rustup.log"
    rustc = tmp_path / "rustc"
    rustc.write_text(
        '#!/bin/sh\nif [ "$RUSTUP_TOOLCHAIN" = 1.89.0 ]; then echo "rustc 1.89.0 (x)"; '
        'else echo "rustc 1.83.0 (x)"; fi\n'
    )
    rustup = tmp_path / "rustup"
    rustup.write_text(
        f'#!/bin/sh\necho "$@" >> {log}\n'
        'if [ "$2" = list ]; then echo 1.83.0-x86_64-unknown-linux-gnu; fi\n'
    )
    rustc.chmod(0o755)
    rustup.chmod(0o755)
    env = {"PATH": f"{tmp_path}:/usr/bin:/bin"}
    require_rustc(env)
    assert env["RUSTUP_TOOLCHAIN"] == "1.89.0"
    assert log.read_text().splitlines() == [
        "toolchain list",
        "toolchain install 1.89.0 --profile minimal",
    ]
