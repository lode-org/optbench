"""Wales OPTIM double-ended band through the ASE socket.

The executable is the optimizer. ``optbench/engines/molecular/fmlip_relay.py`` answers energy and
force requests for the same UMA package the other arms use. A binary that
does not contain the ASE relay is not started, and the odata file never
selects a built-in pair potential.
"""

from __future__ import annotations

import os
import re
import shlex
import shutil
import sys
import time
from pathlib import Path

import numpy as np

from optbench.engines.molecular.arms import _failed, _finish
from optbench.engines.molecular.optim_pin import SOURCE_BYTES, SOURCE_SHA256, SOURCE_URL
from optbench.engines.molecular.protocol import FMAX_EV_A, ROOT, WALL_S, CountingCalculator
from optbench.engines.molecular.subprocess_budget import run_bounded, thread_env

INTERIOR_IMAGES = 16
MAX_ITERATIONS = 100
REFINEMENT_STEPS = 1000
BFGSTS_NEVS = 500
BFGSTS_TANGENT_FIRST = 10
BFGSTS_TANGENT_LATER = 100
# keywords.F90 leaves CEIG at a 1.0D-10 placeholder for the run to replace.
BFGSTS_EIGEN_TOLERANCE = 0.01
BFGSTS_NEVL = 100
BFGSTS_PRECONDITIONER = 1.0
BFGSTS_OVERLAP = 0.0001
NEBK = 5.0
MAXSTEP = 0.2
UPDATES = 4
MAXBFGS = 0.2
DGUESS = 0.1
NEB_DGUESS = 0.001
NEB_MAXERISE = 0.001
MINMAX = 0.01
MAXMAX = 0.5
TRAD = 2.0
# bfgsts.F90 raises CONVU to 2*MINMAX when MINMAX >= CONVU, which the 1.0D-5
# default is, so 0.02 is the EF step stop OPTIM itself applies.
EF_STEP_CONV = 0.02
# USEDIAG 2 takes central differences of the gradient. SECDIFF is their step,
# the 1.0D-3 secdiag.F90 uses for ASE.
USEDIAG = 2
SECDIFF = 0.001
_RELAY_MARK = b"fmlip_relay.py"
_STEP_DUMP = re.compile(r"neb\.([0-9]+)\.xyz")

OPTIM_BLOCKER = (
    "Wales OPTIM did not start. No executable containing fmlip_relay.py was found. "
    f"The public tarball is {SOURCE_URL} ({SOURCE_BYTES} bytes, sha256 {SOURCE_SHA256}). "
    "keywords.F90 accepts an ASE keyword. "
    "INTERFACES/pysocket/ase_interface.f90 starts "
    "SOFTWAREWALES_ROOT/pysocket/fmlip_relay.py. "
    "wales/pysocket is empty and the tarball has no fmlip_relay.py. "
    "This arm supplies optbench/engines/molecular/fmlip_relay.py and launches OPTIM only when the "
    "executable contains that name. "
    "The odata file does not select a built-in pair potential. "
    "No substitute optimizer is launched."
)


def seed_token(seed: int) -> int:
    """RANSEED accepts 0 through 9999. The protocol seeds sit in that range."""
    value = int(seed)
    if value < 0 or value > 9999:
        raise ValueError(f"RANSEED {value} is outside 0..9999")
    return value


def rms_token(n_atoms: int) -> str:
    """Component RMS bound from 0.0514 eV/A and 3N Cartesian components.

    OPTIM's number reader rejects an exponent, so the token is decimal.
    """
    dof = 3 * int(n_atoms)
    if dof < 1:
        raise ValueError("OPTIM needs at least one atom")
    token = f"{float(FMAX_EV_A) / (dof**0.5):.10f}".rstrip("0")
    if token.endswith("."):
        token += "0"
    if float(token) <= 0.0:
        raise RuntimeError("RMSTOL rounded to zero")
    return token


def ase_relay_binary(path: Path) -> bool:
    """True when this executable contains the Fortran ASE relay hook."""
    if not path.is_file() or not os.access(path, os.X_OK):
        return False
    return _RELAY_MARK in path.read_bytes()


def _python_launcher(python: Path, dest: Path) -> str:
    """Write ``dest`` as a launcher and return its file name.

    keywords.F90 keeps the interpreter in 256 characters, and ase_interface.f90
    runs it unquoted from a 1024-character command through the shell. The
    script quotes the absolute path instead. A symlink of a virtualenv interpreter resolves to the
    interpreter outside that environment, so the launcher keeps the
    absolute interpreter inside the script.
    """
    python = Path(python).absolute()
    if not os.access(python, os.X_OK):
        raise FileNotFoundError(f"OPTIM interpreter is missing: {python}")
    script = f"#!/bin/sh\nexec {shlex.quote(str(python))} \"$@\"\n"
    if dest.is_symlink() or dest.exists():
        dest.unlink()
    dest.write_text(script)
    dest.chmod(0o755)
    return dest.name


def find_optim() -> Path | None:
    """Return an OPTIM executable that contains the ASE relay."""
    chosen = os.environ.get("OPTIM_BIN", "")
    if chosen:
        path = Path(chosen).resolve()
        return path if ase_relay_binary(path) else None
    found = shutil.which("OPTIM")
    if found and ase_relay_binary(Path(found)):
        return Path(found)
    return None


def _xyz(path: Path, atoms) -> None:
    symbols = atoms.get_chemical_symbols()
    positions = np.asarray(atoms.get_positions(), dtype=float)
    lines = [str(len(atoms)), "optbench"]
    for symbol, xyz in zip(symbols, positions):
        lines.append(f"{symbol} {xyz[0]:.10f} {xyz[1]:.10f} {xyz[2]:.10f}")
    path.write_text("\n".join(lines) + "\n")


def _finish_file(path: Path, atoms) -> None:
    rows = []
    for xyz in np.asarray(atoms.get_positions(), dtype=float):
        rows.append(f"{xyz[0]:.10f} {xyz[1]:.10f} {xyz[2]:.10f}")
    path.write_text("\n".join(rows) + "\n")


def odata_text(
    xyz: Path,
    python: Path,
    root: Path,
    backend: str,
    model: str,
    charge: int,
    spin: int,
    n_atoms: int,
    iterations: int,
    seed: int,
) -> str:
    """One ASE line plus an explicit NEWNEB band. No pair-potential keyword."""
    token = rms_token(n_atoms)
    for label, value in (
        ("xyz", str(xyz)),
        ("python", str(python)),
        ("root", str(root)),
        ("model", str(model)),
    ):
        if len(value) > 240 or any(char.isspace() for char in value):
            raise ValueError(f"OPTIM {label} path is not one short token")
    lines = [
        "ASE",
        str(xyz),
        str(python),
        str(root),
        backend,
        str(model),
        "cpu",
        "fixcell",
        "nopbc",
        "ev",
        "ang",
        str(int(charge)),
        str(int(spin)),
    ]
    # keywords.F90 reads the keyword and its arguments from one line.
    # NEWNEB's second integer is the LBFGS budget. The band starts there.
    # Its third value is the band RMS stop, which build_optim.py copies into RMSTOL.
    # UPDATES and MAXBFGS slots are BFGSTS tangent space, Rayleigh-Ritz, not run here, NEB.
    # DGUESS slots are BFGSTS tangent space, Rayleigh-Ritz, NEB.
    # CONVERGE is the EF step stop, then the RMS stop. It reads only NOINDEX after them.
    header = " ".join(lines)
    body = [
        header,
        f"NEWNEB {int(INTERIOR_IMAGES)} {int(iterations)} {token}",
        f"NEBK {NEBK}",
        f"BFGSCONV {token}",
        f"CONVERGE {EF_STEP_CONV} {token}",
        f"STEPS {int(REFINEMENT_STEPS)}",
        f"MAXSTEP {MAXSTEP}",
        f"MINMAX {MINMAX}",
        f"MAXMAX {MAXMAX}",
        f"TRAD {TRAD}",
        f"UPDATES {UPDATES} {UPDATES} {UPDATES} {UPDATES}",
        f"MAXBFGS {MAXBFGS} {MAXBFGS} {MAXBFGS} {MAXBFGS}",
        f"DGUESS {DGUESS} {DGUESS} {NEB_DGUESS}",
        f"NEBMAXERISE {NEB_MAXERISE}",
        "DUMPNEBXYZ 1",
        "NONEBMIND",
        f"RANSEED {seed_token(seed)}",
        "OPTIMIZETS",
        "CANDIDATES high",
        (
            f"BFGSTS {int(BFGSTS_NEVS)} {int(BFGSTS_TANGENT_FIRST)} "
            f"{int(BFGSTS_TANGENT_LATER)} {BFGSTS_EIGEN_TOLERANCE} {int(BFGSTS_NEVL)}"
        ),
        f"BFGSTSPC {BFGSTS_PRECONDITIONER}",
        f"BFGSTSTOL {BFGSTS_OVERLAP}",
        "NOHESS",
        f"USEDIAG {int(USEDIAG)}",
        f"SECDIFF {SECDIFF}",
        "SAVECANDIDATES",
        "ALLPOINTS",
    ]
    return "\n".join(body) + "\n"


def _install_relay(root: Path) -> None:
    destination = root / "pysocket"
    destination.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(Path(__file__).with_name("fmlip_relay.py"), destination / "fmlip_relay.py")


def _thread_env(work: Path) -> dict[str, str]:
    env = thread_env()
    root = str(ROOT.parents[2])
    previous = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = root if not previous else root + os.pathsep + previous
    env["OPTBENCH_RELAY_WATCH"] = "1"
    env["OPTBENCH_ORACLE_LEDGER"] = str((work / "oracle_calls.txt").resolve())
    return env


def _oracle_calls(stderr: str) -> int | None:
    """The last complete oracle_calls line. A torn line is ignored."""
    found = None
    for line in stderr.splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[0] == "oracle_calls" and parts[1].isdigit():
            found = int(parts[1])
    return found


def _saved_oracle_calls(path: Path) -> int | None:
    """The relay writes this file after every compute, including before a SIGKILL."""
    if not path.is_file():
        return None
    text = path.read_text().strip()
    if not text.isdigit():
        return None
    return int(text)


def _step_dumps(work: Path) -> list[Path]:
    """LBFGS step dumps neb.<step>.xyz, oldest step first."""
    found = []
    for path in work.iterdir():
        match = _STEP_DUMP.fullmatch(path.name)
        if match is not None and path.is_file():
            found.append((int(match.group(1)), path))
    found.sort(key=lambda item: item[0])
    return [path for _step, path in found]


def _complete_band(path: Path, n_atoms: int) -> bool:
    """True when the xyz file ends on a whole band of INTERIOR_IMAGES + 2 frames."""
    if not path.is_file():
        return False
    text = path.read_text()
    if not text.endswith("\n"):
        return False
    lines = text.splitlines()
    width = INTERIOR_IMAGES + 2
    frames = 0
    index = 0
    while index < len(lines):
        head = lines[index].strip()
        if not head.isdigit() or int(head) != int(n_atoms):
            return False
        stop = index + 2 + int(n_atoms)
        if stop > len(lines):
            return False
        for atom in lines[index + 2 : stop]:
            if len(atom.split()) < 4:
                return False
        frames += 1
        index = stop
    return frames >= width


def _band_file(work: Path, n_atoms: int) -> Path | None:
    """The final neb.xyz, or the latest whole LBFGS step dump after a kill."""
    final = work / "neb.xyz"
    if _complete_band(final, n_atoms):
        return final
    for dump in reversed(_step_dumps(work)):
        if _complete_band(dump, n_atoms):
            return dump
    return None


def _saved_candidate(path: Path, n_atoms: int):
    """Coordinates from SAVECANDIDATES. The file is one unformatted direct-access record."""
    if not path.is_file():
        return None
    raw = path.read_bytes()
    width = 8 * 3 * int(n_atoms)
    if len(raw) != width:
        return None
    positions = np.frombuffer(raw, dtype="<f8").reshape(int(n_atoms), 3).astype(float)
    if not np.isfinite(positions).all():
        raise RuntimeError("OPTIM wrote a non-finite refined transition state")
    return positions


def _last_refinement_point(path: Path, n_atoms: int):
    """Last whole frame of ALLPOINTS. Each frame is n_atoms bare coordinate lines.

    bfgsts.F90 dumps the point each cycle starts from, so the first frame is
    the band image itself. Only a later frame has taken a BFGSTS step.
    """
    if not path.is_file():
        return None
    text = path.read_text()
    if not text.endswith("\n"):
        lines = text.splitlines()[:-1]
    else:
        lines = text.splitlines()
    frames = len(lines) // int(n_atoms)
    if frames < 2:
        return None
    block = lines[(frames - 1) * int(n_atoms) : frames * int(n_atoms)]
    rows = []
    for line in block:
        parts = line.split()
        if len(parts) != 3:
            return None
        try:
            rows.append([float(part.replace('D', 'E').replace('d', 'e')) for part in parts])
        except ValueError:
            return None
    positions = np.asarray(rows, dtype=float)
    if not np.isfinite(positions).all():
        raise RuntimeError("OPTIM wrote a non-finite refinement point")
    return positions


def _refined(work: Path, reactant):
    """OPTIM's own refined candidate, or None when the refinement wrote none."""
    n_atoms = len(reactant)
    source = "points1.out"
    positions = _saved_candidate(work / source, n_atoms)
    if positions is None:
        source = "the last BFGSTS points frame"
        positions = _last_refinement_point(work / "points", n_atoms)
    if positions is None:
        return None
    chosen = reactant.copy()
    chosen.set_positions(positions, apply_constraint=False)
    chosen.info["optim_scored"] = source
    return chosen


def _note(seed: int, iterations: int, backend: str) -> str:
    return (
        f"Wales OPTIM NEWNEB with {INTERIOR_IMAGES} interior images. "
        f"NEWNEB LBFGS takes at most {int(iterations)} steps. "
        f"NEBK is {NEBK}. MAXSTEP is {MAXSTEP}. "
        f"UPDATES is {UPDATES} and MAXBFGS is {MAXBFGS} in all four slots. "
        f"DGUESS is {DGUESS} with NEB slot {NEB_DGUESS}. NEBMAXERISE is {NEB_MAXERISE}. "
        "RMSTOL, BFGSCONV and the CONVERGE RMS stop are 0.0514/sqrt(3N). "
        "NONEBMIND keeps the supplied endpoints. "
        "OPTIMIZETS and BFGSTS refine the highest-energy band image inside OPTIM. "
        f"BFGSTS is NEVS {BFGSTS_NEVS}, NBFGSMAX1 {BFGSTS_TANGENT_FIRST}, "
        f"NBFGSMAX2 {BFGSTS_TANGENT_LATER}, CEIG {BFGSTS_EIGEN_TOLERANCE}, "
        f"NEVL {BFGSTS_NEVL}, BFGSTSPC {BFGSTS_PRECONDITIONER} and BFGSTSTOL {BFGSTS_OVERLAP}. "
        f"BFGSTS takes at most {int(REFINEMENT_STEPS)} steps. "
        f"Its EF step stop is {EF_STEP_CONV}. MINMAX is {MINMAX}, MAXMAX {MAXMAX}, TRAD {TRAD}. "
        f"NOHESS finds the lowest mode by Rayleigh-Ritz with USEDIAG {USEDIAG} and "
        f"SECDIFF {SECDIFF}. "
        "The scored geometry is the SAVECANDIDATES points1.out record, else the last "
        "whole ALLPOINTS frame after a BFGSTS step. A cell with neither is not scored. "
        f"The ASE backend is {backend}. The device is cpu. "
        "Cell and periodicity are fixcell nopbc. Units are ev and ang. "
        f"RANSEED is the cell seed {int(seed)}. "
        "The relay is optbench/engines/molecular/fmlip_relay.py."
    )


def search(
    reactant,
    product,
    base,
    charge: int,
    spin: int,
    seed: int,
    work: Path,
    panel: str,
    *,
    backend: str,
    model: str,
    iterations: int,
):
    """Run one OPTIM band. ``backend`` is ``uma`` for a campaign cell."""
    binary = find_optim()
    note = _note(seed, iterations, backend)
    if binary is None:
        return _failed(
            RuntimeError(OPTIM_BLOCKER),
            None,
            None,
            geometry_note=note,
            library="optim",
            threshold_note="OPTIM did not run, so 0.0514 eV/A was not applied.",
        )
    work = Path(work)
    work.mkdir(parents=True, exist_ok=True)
    root = work / "softwarewales"
    _install_relay(root)
    xyz = work / "reactant.xyz"
    _xyz(xyz, reactant)
    _finish_file(work / "finish", product)
    python = Path(os.environ.get("OPTBENCH_PYTHON", sys.executable))
    # getparams.F90 stores the ASE filename in an 80-character buffer.
    # OPTIM runs in work, so short names beside odata stay whole.
    model_token = model
    model_path = Path(model)
    if model_path.is_file():
        link = work / ("model" + model_path.suffix)
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(model_path.resolve())
        model_token = link.name
    python_token = "./" + _python_launcher(python, work / "python")
    (work / "odata").write_text(
        odata_text(
            Path("reactant.xyz"),
            python_token,
            Path("softwarewales"),
            backend,
            model_token,
            charge,
            spin,
            len(reactant),
            iterations,
            seed,
        )
    )
    threshold = (
        f"Protocol force is {FMAX_EV_A:.4f} eV/A on one atom. "
        "RMSTOL is that value divided by sqrt(3N) on the band gradient. "
        "optimizer_stopped is the rescored atomic force."
    )
    stderr = ""
    # run_bounded returns a wall-kill flag and does not raise TimeoutError.
    # A rescore error is raised after that clock has already been stored.
    elapsed = None
    try:
        band = work / "neb.xyz"
        ledger = work / "oracle_calls.txt"
        for stale in (
            band,
            work / "points1.out",
            work / "points",
            work / "energies",
            ledger,
            ledger.with_name(ledger.name + ".partial"),
            *_step_dumps(work),
        ):
            stale.unlink(missing_ok=True)
        started = time.monotonic()
        code, stdout, stderr, timed_out = run_bounded(
            [str(binary)], work, _thread_env(work), WALL_S
        )
        elapsed = time.monotonic() - started
        (work / "optim.out").write_text(stdout)
        (work / "optim.err").write_text(stderr)
        # The ledger is replaced whole after every compute. A stderr line
        # cut inside its digits would otherwise look like a smaller count.
        calls = _saved_oracle_calls(ledger)
        if calls is None:
            calls = _oracle_calls(stderr)
        # DUMPNEBXYZ writes neb.<step>.xyz during LBFGS. neb.xyz is written
        # when the band finishes, so a wall kill leaves the step dumps.
        scored = _band_file(work, len(reactant))
        if scored is None:
            why = "wall" if timed_out else f"exit {code}"
            detail = stderr.strip().splitlines()[-1] if stderr.strip() else why
            raise RuntimeError(f"OPTIM wrote no neb.xyz ({detail})")
        refined = _refined(work, reactant)
        if refined is None:
            why = "wall" if timed_out else f"exit {code}"
            detail = stderr.strip().splitlines()[-1] if stderr.strip() else why
            return _failed(
                RuntimeError(f"OPTIM wrote no refined transition state ({detail})"),
                elapsed,
                calls,
                geometry_note=note,
                library="optim",
                threshold_note=threshold,
            )
        counter = CountingCalculator(base)
        refined.calc = counter.calc
        refined.get_forces()
        chosen, evaluated = refined, 1
        chosen.info.update({"charge": int(charge), "spin": int(spin)})
        reason = "OPTIM wall" if timed_out else f"OPTIM exit {code}"
        reason = f"{reason}, scored {chosen.info.pop('optim_scored')}"
        # _finish casts the count to int, so an unknown count is restored after it.
        row = _finish(
            panel,
            chosen,
            counter,
            0 if calls is None else calls,
            elapsed,
            False,
            reason,
            geometry_note=note,
            library="optim",
            threshold_note=threshold,
        )
        row["force_calls"] = calls
        row["validation_calls"] = int(row["validation_calls"]) + evaluated
        return row
    except Exception as exc:
        saved = _saved_oracle_calls(work / "oracle_calls.txt")
        if saved is None:
            saved = _oracle_calls(stderr)
        return _failed(
            exc,
            elapsed,
            saved,
            geometry_note=note,
            library="optim",
            threshold_note=threshold,
        )


def run_optim(reactant, product, base, charge, spin, seed, work, panel: str):
    """Campaign entry. The backend is the cell UMA package."""
    package = getattr(base, "package", None)
    if find_optim() is None:
        return _failed(
            RuntimeError(OPTIM_BLOCKER),
            None,
            None,
            geometry_note=OPTIM_BLOCKER,
            library="optim",
            threshold_note="OPTIM did not run, so 0.0514 eV/A was not applied.",
        )
    if package is None:
        return _failed(
            FileNotFoundError("the OPTIM arm needs calculator.package, the UMA .pt2 path"),
            None,
            None,
            geometry_note="ASE backend uma requires the traced package.",
            library="optim",
            threshold_note="OPTIM did not run, so 0.0514 eV/A was not applied.",
        )
    return search(
        reactant,
        product,
        base,
        charge,
        spin,
        seed,
        work,
        panel,
        backend="uma",
        model=str(package),
        iterations=MAX_ITERATIONS,
    )
