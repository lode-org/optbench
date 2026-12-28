"""GPRidge under the molecular OptBench protocol, not the one-seed published table.

The publication manifests live in ``data/``. This arm keeps those
method flags and replaces the force, the wall, the thread count and the seed.
The drivers are GPRidge v1.6.0. ``gprn`` passes ``--irc-certificate false``.

Birkholz in the publication is ``gprn`` followed by ``gprd``. The band peak
and its tangent seed the dimer. A band-only result is not reported as GPRidge.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
import tomllib
from pathlib import Path

from optbench.engines.molecular.arms import _failed, _finish
from optbench.engines.molecular.protocol import (
    DATA,
    FMAX_EV_A,
    START_DISPLACEMENT_A,
    WALL_S,
    CountingCalculator,
)
from optbench.engines.molecular.subprocess_budget import run_bounded, thread_env

_BAKER = "native_baker_paper_c555918f7.json"
_BIRKHOLZ = "native_birkholz_paper_c555918f7.json"
_DIMER_PARAMS = "paper_c555918f7.toml"
_ORACLE = re.compile(r"Oracle calls \(to convergence\):\s*(\d+)")
_CERTIFICATE = re.compile(
    r"^Oracle calls \(certificate\):\s*(\d+)\s*$",
    re.MULTILINE,
)
_MIDPOINT = re.compile(
    r"Final midpoint coordinates \(\d+ atoms\):\s*\n"
    r"(.*?)End of final midpoint coordinates",
    re.S,
)
_FORCE_NORM = {
    "max_force_on_atom": "maxForceOnAtom",
    "l2": "l2Norm",
}


class DimerExit(RuntimeError):
    """A Birkholz gprd result that is not a finished GPRidge cell.

    ``calls`` is the oracle total already spent, or None when no count was
    printed. ``validation`` is the native certificate printed beside that
    total. The midpoint is not adopted.
    """

    def __init__(self, message: str, calls: int | None, wall: float, validation: int = 0) -> None:
        super().__init__(message)
        self.calls = None if calls is None else int(calls)
        self.wall = float(wall)
        self.validation = int(validation)


def publication_config(panel: str, seed: int) -> dict:
    """Manifest flags, then the protocol force, wall inputs, threads and seed."""
    name = _BAKER if panel == "baker" else _BIRKHOLZ
    if panel not in {"baker", "birkholz"}:
        raise ValueError(f"unknown panel {panel}")
    config = json.loads((DATA / name).read_text())
    config.pop("cells", None)
    config["force_tolerance"] = FMAX_EV_A
    config["band_stage_force"] = FMAX_EV_A
    config["seed"] = int(seed)
    config["linalg_threads"] = 1
    config["kernel_threads"] = 1
    config["oracle_device"] = "cpu"
    return config


def _source_root() -> Path:
    source = os.environ.get("GPR_SOURCE_ROOT", "")
    if not source:
        raise FileNotFoundError("GPR_SOURCE_ROOT is unset")
    root = Path(source)
    if not root.is_dir():
        raise FileNotFoundError(f"GPR_SOURCE_ROOT is not a directory: {root}")
    return root


def _ensure_path(folder: Path) -> None:
    text = str(folder)
    if text not in sys.path:
        sys.path.insert(0, text)


def _native_case():
    """The campaign handoff that turns a band peak into a dimer seed."""
    from optbench.engines.molecular import native_band

    return native_band


def _campaign_counts():
    """The campaign oracle-count parsers, which read flushed progress.

    Oracle counts never come from a replaced ``_native_case``.
    """
    from optbench.engines.molecular import native_band

    return native_band


def _text(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    return str(value)


def molecular_box(base) -> float:
    """The molecular box stored on the UMA calculator. There is no 25 A fallback."""
    box = getattr(base, "box", None)
    if box is None:
        raise RuntimeError("the GPRidge arm needs calculator.box, the UMA molecular_box")
    value = float(box)
    if not value > 0.0:
        raise RuntimeError(f"UMA molecular_box {value} is not positive")
    return value


def _environment_types_argument(panel: str, work: Path) -> list[str]:
    config = publication_config(panel, 1)
    if not bool(config["pair_environment_types"]):
        return []
    dest = Path(work) / "environment.types.dat"
    if not dest.is_file():
        raise FileNotFoundError(
            "Birkholz GPRidge needs the knn+soap environment types of the endpoints"
        )
    return ["--gp-environment-types", str(dest)]


def write_environment_types(
    work: Path, reactant_path: Path, product_path: Path
) -> Path:
    """Assign knn+soap types the way prepare_native_campaign.py does.

    The campaign calls ``environment_types`` with that descriptor. The
    resolved knn+soap settings are a 4 A cutoff, 4 neighbours, one hop
    and no fixed distance threshold.
    """
    from ase.io import read

    _ensure_path(_source_root() / "scripts")
    from gp_environment_types import environment_types, write_types_file

    frames = [
        read(reactant_path, index=-1, format="eon", parallel=False),
        read(product_path, index=-1, format="eon", parallel=False),
    ]
    _labels, report = environment_types(
        frames,
        descriptor="knn+soap",
        cutoff=4.0,
        neighbors=4,
        threshold=None,
        hops=1,
        decaf_radius=None,
    )
    dest = Path(work) / "environment.types.dat"
    write_types_file(dest, report)
    return dest


def dimer_parameters(reactant_path: Path) -> dict:
    """Published dimer settings with the protocol force and the written cell."""
    with (DATA / _DIMER_PARAMS).open("rb") as stream:
        parameters = tomllib.load(stream)
    from ase.io import read

    frame = read(reactant_path, index=-1, format="eon", parallel=False)
    cell = frame.cell.array.reshape(-1).tolist()
    config = publication_config("birkholz", 1)
    parameters["cellDimensions"] = [float(value) for value in cell]
    parameters["problem"]["finalConvergenceForce"] = float(config["force_tolerance"])
    parameters["problem"]["convergenceForceNorm"] = _FORCE_NORM[config["force_norm"]]
    return parameters


def write_dimer_params(dest: Path, reactant_path: Path) -> Path:
    """Write ``params.bin`` with ``populate_message_from_toml``."""
    import capnp

    root = _source_root()
    _ensure_path(root / "scripts")
    from prepare_petmad_assets import populate_message_from_toml

    parameters = dimer_parameters(reactant_path)
    schema = capnp.load(str(root / "schema" / "gprd_params.capnp"))
    message = populate_message_from_toml(parameters, schema)
    dest = Path(dest)
    with dest.open("wb") as handle:
        message.write(handle)
    return dest


def dimer_command(
    binary,
    model,
    charge,
    spin,
    cell: Path,
    saddle: Path,
    params: Path,
    archive: Path,
    remaining_s: float,
    seed: int,
    energy_floor: float | None = None,
    stencil: bool = False,
) -> list[str]:
    """``gprd`` argv for the Birkholz dimer that follows the band seed.

    The flags are the ones ``run_native_case`` sends for this manifest.
    Threads, device and the remaining wall are the molecular protocol.
    """
    config = publication_config("birkholz", seed)
    saddle = Path(saddle)
    argv = [
        str(binary),
        "--pos",
        str(saddle / "pos.con"),
        "--orient",
        str(saddle / "direction.dat"),
        "--config",
        str(params),
        "--converged-force",
        f"{FMAX_EV_A:.4f}",
        "--convergence-force-norm",
        "max_force_on_atom",
        "--gp-active-posterior",
        _text(config["active_posterior"]),
        "--gp-environment-residuals",
        _text(config["environment_residuals"]),
        "--theta-shift-skip-auto",
        _text(config["theta_shift_skip_auto"]),
        "--gp-prior-mean-statistic",
        str(config["prior_mean_statistic"]),
        "--gp-pair-cutoff",
        str(config["pair_cutoff"]),
        "--gp-pair-cutoff-width",
        str(config["pair_cutoff_width"]),
        "--potential",
        "uma",
        "--model",
        str(model),
        "--task-name",
        "omol",
        "--uma-charge",
        str(int(charge)),
        "--uma-spin",
        str(int(spin)),
        "--device",
        str(config["oracle_device"]),
        "--gp-nonperiodic",
        _text(config["gp_nonperiodic"]),
        "--dimer-kappa-beta",
        str(config["dimer_kappa_beta"]),
        "--uncertainty-mode",
        "map",
        "--hyperparameter-mode",
        str(config["dimer_hyperparameter_mode"]),
        "--gp-variance-subset",
        str(config["dimer_gp_variance_subset"]),
        "--gp-anneal-stage",
        _text(config["gp_anneal_stage"]),
        "--gp-anneal-budget",
        str(config["gp_anneal_budget"]),
        "--gp-anneal-every",
        str(config["gp_anneal_every"]),
        "--gp-model-profile",
        "gprd_zbl",
        "--gp-zbl-prior-mean",
        "true",
        "--gp-hssvd",
        _text(config["dimer_hssvd"]),
        "--gp-no-output-norm",
        _text(config["dimer_no_output_norm"]) if "dimer_no_output_norm" in config else "true",
        "--gp-learn-noise",
        _text(config["learn_noise"]),
        "--linalg-threads",
        str(config["linalg_threads"]),
        "--kernel-threads",
        str(config["kernel_threads"]),
        "--gp-observation-archive",
        "auto",
        "--gp-seed-archive",
        str(archive),
        "--gp-seed-noise",
        str(config["dimer_seed_noise"]),
        "--report-level",
        str(config["gp_report_level"]),
        "--max-wall-seconds",
        f"{float(remaining_s):.6f}",
    ]
    argv.extend(_environment_types_argument("birkholz", cell))
    argv.extend(_engine_dir_argument(binary))
    if energy_floor is not None:
        argv.extend(["--dimer-energy-floor", repr(float(energy_floor))])
    if stencil:
        argv.extend([
            "--oracle-stencil",
            str(saddle / "oracle-stencil.json"),
            "--oracle-stencil-step",
            "0.01",
        ])
    return argv


def _band_engine(config: dict) -> str:
    """Name this gprn accepts for the publication band engine.

    Manifests written before the rename still say dest-lbfgs.
    """
    engine = str(config["band_engine"])
    if engine == "dest-lbfgs":
        return "rg-lbfgs"
    return engine


def band_command(binary, reactant, product, model, charge, spin, seed, work, panel: str):
    """``gprn`` argv. ``--converged-force`` is 0.0514 on both panels."""
    config = publication_config(panel, seed)
    single = panel == "birkholz"
    maxiter = config["band_stage_max_iterations"] if single else config["band_max_iterations"]
    use_mmf = bool(config["baker_use_mmf"]) and not single
    work = Path(work)
    argv = [
        str(binary),
        "--reactant",
        str(reactant),
        "--product",
        str(product),
        "--nebmode",
        str(config["band_mode"]),
        "--use-mmf",
        _text(use_mmf),
        "--nimages",
        str(config["band_images"]),
        "--converged-force",
        f"{FMAX_EV_A:.4f}",
        "--convergence-force-norm",
        "max_force_on_atom",
        "--irc-certificate",
        "false",
        "--mmf-perturb",
        f"{START_DISPLACEMENT_A:.2f}",
        "--max-iterations",
        str(maxiter),
        "--max-wall-seconds",
        str(WALL_S),
        "--climbing-image-converged-only",
        _text(config["climbing_image_converged_only"]),
        "--climbing-image",
        "true",
        "--ci-index-certificate",
        _text(config["ci_index_certificate"]),
        "--band-refinements",
        str(config.get("band_refinements", 0)),
        "--band-certificate-force-scale",
        str(config["band_certificate_force_scale"]),
        "--idpp",
        "true",
        "--sidpp",
        "true",
        "--sidpp-geodesic",
        _text(config["sidpp_geodesic"]),
        "--gp-manifold-chart",
        "false",
        "--gp-active-posterior",
        _text(config["active_posterior"]),
        "--gp-environment-residuals",
        _text(config["environment_residuals"]),
        "--gp-prior-mean-statistic",
        str(config["prior_mean_statistic"]),
        "--gp-pair-cutoff",
        str(config["pair_cutoff"]),
        "--gp-pair-cutoff-width",
        str(config["pair_cutoff_width"]),
        "--potential",
        "uma",
        "--model",
        str(model),
        "--task-name",
        "omol",
        "--uma-charge",
        str(int(charge)),
        "--uma-spin",
        str(int(spin)),
        "--device",
        "cpu",
        "--gp-nonperiodic",
        _text(config["gp_nonperiodic"]),
        "--dimer-kappa-beta",
        str(config["dimer_kappa_beta"]),
        "--gp-model-profile",
        "gprd_zbl",
        "--gp-zbl-prior-mean",
        "true",
        "--gp-learn-noise",
        _text(config["learn_noise"]),
        "--seed-full-chain",
        "true",
        "--geometric-spring",
        "false",
        "--spring-constant",
        str(config["spring_constant"]),
        "--ls-prior",
        "true",
        "--uncertainty-mode",
        "map",
        "--hyperparameter-mode",
        str(config["hyperparameter_mode"]),
        "--neb-band-engine",
        _band_engine(config),
        "--gp-adaptive-prune",
        "true",
        "--gp-adaptive-prune-max",
        str(config["band_max_observations"]),
        "--gp-hssvd",
        _text(config["band_hssvd"]),
        "--linalg-threads",
        "1",
        "--kernel-threads",
        "1",
        "--seed",
        str(int(seed)),
        "--gp-observation-archive",
        "auto",
        "--output",
        str(work / "band.h5"),
        "--full-h5",
        "true",
        "--write-con",
        str(work / "band.con"),
        "--gp-drift-budget",
        _text(config["gp_drift_budget"]),
        "--kernel-support-freezes-band",
        _text(config["kernel_support_freezes_band"]),
        "--band-midpoint-certificate",
        _text(config["band_midpoint_certificate"]),
        "--gp-report-level",
        str(config["gp_report_level"]),
    ]
    argv.extend(_environment_types_argument(panel, work))
    argv.extend(_engine_dir_argument(binary))
    if "mmf_handoff_policy" in config:
        argv += ["--mmf-handoff-policy", str(config["mmf_handoff_policy"])]
    if "theta_shift_skip_auto" in config:
        argv += ["--theta-shift-skip-auto", _text(config["theta_shift_skip_auto"])]
    if config.get("gp_anneal_stage") is not None:
        argv += ["--gp-anneal-stage", _text(config["gp_anneal_stage"])]
        for key in ("gp_anneal_budget", "gp_anneal_every"):
            if key in config:
                argv += ["--" + key.replace("_", "-"), str(config[key])]
    return argv


def locate_gprn() -> Path | None:
    return _executable("gprn")


def locate_gprd() -> Path | None:
    return _executable("gprd")


def _executable(name: str) -> Path | None:
    build = os.environ.get("GPR_NATIVE_BUILD", "")
    candidates = []
    if build:
        candidates.append(Path(build) / name)
        candidates.append(Path(build) / "bin" / name)
    candidates.append(Path("/src/runtime/build-native") / name)
    for path in candidates:
        if path.is_file() and os.access(path, os.X_OK):
            return path
    return None


def birkholz_blockers() -> str:
    """Why the Birkholz dimer stage cannot start. Empty when it can."""
    missing = []
    if locate_gprd() is None:
        missing.append("gprd")
    source = os.environ.get("GPR_SOURCE_ROOT", "")
    root = Path(source) if source else None
    schema = None if root is None else root / "schema" / "gprd_params.capnp"
    assets = None if root is None else root / "scripts" / "prepare_petmad_assets.py"
    if schema is None or not schema.is_file():
        missing.append("schema/gprd_params.capnp (GPR_SOURCE_ROOT)")
    if assets is None or not assets.is_file():
        missing.append("scripts/prepare_petmad_assets.py")
    if not missing:
        return ""
    return (
        "Birkholz GPRidge is gprn followed by gprd. "
        "A band-only result is not reported as GPRidge. Missing: " + ", ".join(missing) + "."
    )


def _closed_stream(text: str) -> str:
    """Drop a trailing partial line.

    A killed driver can return after some digits of a count and before
    the newline. That prefix is not a finished oracle line.
    """
    if not text or text.endswith("\n"):
        return text
    cut = text.rfind("\n")
    if cut < 0:
        return ""
    return text[: cut + 1]


def _counted_text(stdout: str, stderr: str) -> str:
    return "".join(
        part for part in (_closed_stream(stdout), _closed_stream(stderr)) if part
    )


def oracle_calls(text: str) -> int | None:
    """Band oracle calls from the terminal line, else flushed progress.

    A parent wall can stop gprn after ``[gp_oie] ... oracle_calls=N`` and
    before ``Oracle calls (to convergence)``. That progress is a lower bound.
    """
    found = _ORACLE.findall(text)
    if found:
        return int(found[-1])
    return _campaign_counts().oracle_calls(text, "gprn")


def native_certificate_calls(text: str) -> int:
    """Stencil calls gprd subtracted from ``Oracle calls (dimer total)``.

    The driver prints that remainder as ``Oracle calls (certificate)``.
    It certifies the reported midpoint, so it is not part of the search total.
    """
    found = _CERTIFICATE.findall(text)
    if not found:
        return 0
    return int(found[-1])


def _note(panel: str) -> str:
    if panel == "birkholz":
        stage = (
            "The 200-iteration band is only a seed for gprd. "
            "pair_environment_types is true, and both stages read the "
            "knn+soap environment types of the endpoints. "
            "gprd starts at the band peak, keeps the wall the band did not "
            "use, and the reported geometry is the dimer midpoint."
        )
    else:
        stage = (
            "Baker is the climbing-image band, 1000 iterations, one refinement. "
            "pair_environment_types is false, so --gp-environment-types is omitted."
        )
    return (
        "GPRidge v1.6.0 publication flags come from "
        f"data/native_{panel}_paper_c555918f7.json. "
        "Protocol overrides: force_tolerance and band_stage_force "
        f"are {FMAX_EV_A:.4f} eV/A, not 0.0514221 and not 0.1. "
        f"The cell wall is {WALL_S} s. linalg-threads and kernel-threads are 1. "
        "The seed is the cell seed. uncertainty-mode is map. device is cpu. "
        "band_engine dest-lbfgs is passed as rg-lbfgs. "
        "convergence-force-norm is max_force_on_atom. "
        "irc-certificate is false. "
        f"mmf-perturb is {START_DISPLACEMENT_A} A. "
        "The molecular box is calculator.box with pbc false. " + stage
    )


_ENGINE_PARTS = ("subprojects", "rgpot", "CppCore", "rgpot", "UmaPot")


def _named_engine() -> Path | None:
    """Directory of the ``libuma_engine.so`` named by ``GPR_UMA_ENGINE``."""
    named = os.environ.get("GPR_UMA_ENGINE", "")
    if not named:
        return None
    path = Path(named)
    if path.name != "libuma_engine.so" or not path.is_file():
        raise FileNotFoundError(f"GPR_UMA_ENGINE {named} is not libuma_engine.so")
    return path.parent.resolve()


def _engine_folders(binary=None) -> list[str]:
    roots = []
    named = _named_engine()
    folders: list[str] = []
    seen: set[Path] = set()
    if named is not None:
        folders.append(str(named))
        seen.add(named)
    build = os.environ.get("GPR_NATIVE_BUILD", "")
    if build:
        roots.append(Path(build))
    if binary is not None:
        roots.append(Path(binary).parent)
    found = locate_gprn() or locate_gprd()
    if found is not None:
        roots.append(found.parent)
    for root in roots:
        folder = root.joinpath(*_ENGINE_PARTS)
        if not (folder / "libuma_engine.so").is_file():
            continue
        resolved = folder.resolve()
        if resolved in seen:
            continue
        seen.add(resolved)
        folders.append(str(folder))
    return folders


def _real_driver(binary) -> bool:
    path = Path(binary)
    return path.is_file() and os.access(path, os.X_OK)


def _engine_dir_argument(binary) -> list[str]:
    """``--engine-dir`` for the UMA engine built beside the driver."""
    folders = _engine_folders(binary)
    if not folders:
        return []
    return ["--engine-dir", folders[0]]


def _search_env() -> dict[str, str]:
    """One thread, and the UMA engine built beside gprn when it is present."""
    env = thread_env()
    folders = _engine_folders()
    if not folders:
        return env
    previous = env.get("RGPOT_ENGINE_PATH", "")
    joined = ":".join(folders)
    env["RGPOT_ENGINE_PATH"] = joined if not previous else joined + ":" + previous
    return env


def _launch(command: list[str]) -> list[str]:
    """Start a single-rank driver directly, also when mpirun is on PATH.

    Each parallel cell would start its own mpirun. ``--bind-to core`` binds
    the only rank of every one to core 0, and the cells would share it.
    """
    return list(command)


def _write_endpoints(reactant, product, work: Path, box: float) -> tuple[Path, Path]:
    from ase.io import write

    cell = [float(box), float(box), float(box)]
    paths = []
    for atoms, name in ((reactant, "reactant.con"), (product, "product.con")):
        frame = atoms.copy()
        frame.set_cell(cell, scale_atoms=False, apply_constraint=False)
        frame.set_pbc(False)
        path = work / name
        write(path, frame, format="eon", parallel=False, append=False)
        paths.append(path)
    return paths[0], paths[1]


def _con_positions(path: Path):
    """Positions of every frame.

    gprn writes CON spec v4 with a Forces block. ASE's eon reader rejects
    that block. ``run_native_case._read_con_frames`` skips it and also
    reads a midpoint, which is one frame.
    """
    from ase.io import read

    try:
        frames = read(path, index=":", format="eon", parallel=False)
    except ValueError:
        frames = None
    else:
        if not isinstance(frames, list):
            frames = [frames]
        return [frame.get_positions() for frame in frames]
    rows, _energies = _native_case()._read_con_frames(path)
    return [row.reshape(-1, 3) for row in rows]


def _runtime_manifest() -> dict:
    candidates = []
    build = os.environ.get("GPR_NATIVE_BUILD", "")
    if build:
        candidates.append(Path(build) / "runtime.json")
    binary = locate_gprd()
    if binary is not None:
        candidates.append(binary.parent / "runtime.json")
    for path in candidates:
        if path.is_file():
            return json.loads(path.read_text())
    return {}


def _gprd_capabilities(binary) -> dict:
    """Dimer flags this gprd accepts.

    ``runtime.json`` records them when the build wrote that manifest.
    A scalapack build that did not write it is asked through ``--help``.
    """
    recorded = _runtime_manifest().get("capabilities", {}).get("gprd")
    if isinstance(recorded, dict) and recorded:
        return {str(name): bool(value) for name, value in recorded.items()}
    path = Path(binary)
    if not (path.is_file() and os.access(path, os.X_OK)):
        return {}
    try:
        done = subprocess.run(
            [str(path), "--help"],
            capture_output=True,
            text=True,
            timeout=30,
            env=_search_env(),
            check=False,
        )
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"gprd --help failed: {exc}") from exc
    if done.returncode != 0:
        raise RuntimeError(f"gprd --help returned {done.returncode}")
    text = done.stdout + "\n" + done.stderr
    return {
        "dimer_energy_floor": "--dimer-energy-floor" in text,
        "oracle_stencil": "--oracle-stencil" in text,
    }


def _energy_floor(work: Path, binary, capabilities: dict | None = None) -> float | None:
    """Native dimer floor, only when this gprd build accepts the flag."""
    if capabilities is None:
        capabilities = _gprd_capabilities(binary)
    if not capabilities.get("dimer_energy_floor", False):
        return None
    return float(_native_case().band_endpoint_floor(Path(work)))


def _con_symbols(path: Path) -> list[list[str]]:
    """Symbols of every frame, in the order the file stores its atoms.

    A component is its symbol, a ``Coordinates of Component N`` line and its
    atoms. The atom counts are the eighth of the nine header lines.
    """
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    frames: list[list[str]] = []
    counts: list[int] = []
    for i, line in enumerate(lines):
        if not line.startswith("Coordinates of Component"):
            continue
        component = int(line.split()[-1])
        if component == 1:
            counts = [int(count) for count in lines[i - 3].split()]
            frames.append([])
        frames[-1].extend([lines[i - 1].strip()] * counts[component - 1])
    return frames


def _score_con(path: Path, reactant, base):
    from ase import Atoms

    # ASE's eOn writer groups atoms by species, so the file order is not the
    # reactant order. The reactant supplies only the cell and pbc.
    frames = [
        Atoms(
            symbols=symbols,
            positions=positions,
            cell=reactant.get_cell(),
            pbc=reactant.get_pbc(),
        )
        for symbols, positions in zip(_con_symbols(path), _con_positions(path), strict=True)
    ]
    internal = frames[1:-1] if len(frames) > 2 else frames
    counter = CountingCalculator(base)
    chosen = None
    best = None
    for probe in internal:
        probe.calc = counter.calc
        energy = float(probe.get_potential_energy())
        if best is None or energy >= best:
            best = energy
            chosen = probe
    if chosen is None:
        raise RuntimeError(f"{path.name} has no geometry")
    # The shared calculator keeps the last interior frame.
    cached = getattr(counter.calc, "results", None)
    if isinstance(cached, dict):
        counter.calc.results = {}
    chosen.get_forces()
    return chosen, counter


def _birkholz_dimer(
    reactant,
    reactant_path,
    package,
    charge,
    spin,
    seed,
    work,
    band_text,
    band_calls,
    started,
    base,
):
    """Hand the band peak to gprd inside the same 600 s cell budget."""
    try:
        native = _native_case()
        band_dir = Path(work)
        saddle = band_dir / "saddle"
        saddle.mkdir(parents=True, exist_ok=True)
        (band_dir / "gprn.log").write_text(band_text)
        native.band_peak(band_dir, reactant_path, saddle)
        # gprn writes its book beside band.h5. gprd does not count the rows
        # of its seed, so a book from anywhere else would hide oracle calls.
        archive = band_dir / "obs-archive"
        if archive.is_symlink() or not archive.is_dir():
            raise RuntimeError("gprn wrote no obs-archive")
        params = write_dimer_params(saddle / "params.bin", reactant_path)
        dimer = locate_gprd()
        if dimer is None:
            raise FileNotFoundError(
                "gprd was not found under GPR_NATIVE_BUILD or /src/runtime/build-native"
            )
        if _real_driver(dimer) and not _engine_folders(dimer):
            raise FileNotFoundError(
                "libuma_engine.so was not found via GPR_UMA_ENGINE or GPR_NATIVE_BUILD"
            )
        capabilities = _gprd_capabilities(dimer)
        floor = _energy_floor(band_dir, dimer, capabilities)
        stencil = bool(capabilities.get("oracle_stencil", False))
        remaining = float(WALL_S) - (time.monotonic() - started)
        if remaining <= 0.0:
            raise RuntimeError("GPRidge wall ended before the Birkholz dimer")
        remaining = float(f"{remaining:.6f}")
        if remaining <= 0.0:
            raise RuntimeError("GPRidge wall ended before the Birkholz dimer")
        command = dimer_command(
            dimer,
            package,
            charge,
            spin,
            band_dir,
            saddle,
            params,
            archive,
            remaining,
            seed,
            floor,
            stencil,
        )
    except DimerExit:
        raise
    except Exception as exc:
        raise DimerExit(str(exc), int(band_calls), time.monotonic() - started) from exc
    try:
        rc, stdout, stderr, timed_out = run_bounded(
            _launch(command), saddle, _search_env(), remaining
        )
    except DimerExit:
        raise
    except Exception as exc:
        raise DimerExit(str(exc), int(band_calls), time.monotonic() - started) from exc
    wall = time.monotonic() - started
    raw = stdout + "\n" + stderr
    text = _counted_text(stdout, stderr)
    # Parse before the log write. A write failure keeps a dimer total
    # and certificate that gprd has already printed.
    spent = int(band_calls)
    certificate = 0
    bound = ""
    try:
        counts = _campaign_counts()
        dimer_calls = counts.oracle_calls(text, "gprd")
        complete = counts.dimer_calls_complete(text, require_total=stencil, returncode=rc)
        if dimer_calls is not None:
            spent += int(dimer_calls)
            if not complete:
                bound = "; the gprd oracle count is a lower bound"
        certificate = native_certificate_calls(text)
        (saddle / "gprd.log").write_text(raw)
        (saddle / "gprd.out").write_text(stdout)
        (saddle / "gprd.err").write_text(stderr)
    except DimerExit:
        raise
    except Exception as exc:
        raise DimerExit(str(exc) + bound, spent, wall, certificate) from exc
    # Exit 1 is an unconverged search, and also a converged search whose GP
    # state write failed. Both print a midpoint. run_native_case raises before
    # it adopts that midpoint. A parent timeout is the same refusal.
    # Exit 0 and exit 2 stay scoreable. Spent calls stay on the failed row.
    if timed_out or rc not in (0, 2) or dimer_calls is None or not complete:
        if timed_out:
            message = "GPRidge wall ended during the Birkholz dimer"
        elif rc not in (0, 2):
            message = f"gprd return {rc} is not a finished Birkholz dimer"
        elif dimer_calls is None:
            message = (
                f"gprd return {rc} timed_out={timed_out} did not report oracle calls"
            )
        else:
            message = f"gprd return {rc} printed no Oracle calls (dimer total)"
        raise DimerExit(message + bound, spent, wall, certificate)
    match = _MIDPOINT.search(text)
    if match is None:
        raise DimerExit("gprd reported no final midpoint", spent, wall, certificate)
    try:
        rows = [
            [float(value) for value in line.split()]
            for line in match.group(1).strip().splitlines()
            if line.split()
        ]
        native.write_positions(reactant_path, rows, saddle / "pos.con")
        chosen, counter = _score_con(saddle / "pos.con", reactant, base)
    except Exception as exc:
        raise DimerExit(str(exc), spent, wall, certificate) from exc
    return chosen, counter, spent, wall, f"gprd return code {rc}", text


# What the arm, gprn and gprd write into a seed directory. The UMA package
# cache in .rgpot-cache holds no observations and stays.
_STALE_OUTPUTS = (
    "band.con",
    "band.con.corpus",
    "band.h5",
    "environment.types.dat",
    "gp-state.npz",
    "gprn.err",
    "gprn.log",
    "gprn.out",
    "product.con",
    "reactant.con",
    "saddle",
    "seed-provenance.txt",
)
_STALE_BOOKS = ("dimer-trace", "obs-archive")


def _remove(path: Path) -> None:
    """Remove a file or a directory. A link goes and its target stays."""
    if path.is_dir() and not path.is_symlink():
        shutil.rmtree(path)
    else:
        path.unlink(missing_ok=True)


def _clear_books(folder: Path) -> None:
    """Remove every obs-archive and dimer-trace below folder, outside .rgpot-cache."""
    for path in folder.iterdir():
        if path.name in _STALE_BOOKS:
            _remove(path)
        elif path.name != ".rgpot-cache" and path.is_dir() and not path.is_symlink():
            _clear_books(path)


def _clear_stale_outputs(work: Path) -> None:
    """Remove the outputs of an earlier attempt in this seed directory.

    gprn adopts every row of an existing obs-archive and does not count it.
    A run that writes no band.con would leave the earlier band to be scored.
    """
    for name in _STALE_OUTPUTS:
        _remove(work / name)
    _clear_books(work)


def run_gpridge(reactant, product, base, charge, spin, seed, work: Path, panel: str):
    note = _note(panel)
    library = "gpridge"
    # A failed row keeps the band calls and wall measured before the error.
    calls = None
    wall = None
    bound = ""
    try:
        if panel == "birkholz":
            blocked = birkholz_blockers()
            if blocked:
                raise FileNotFoundError(blocked)
        binary = locate_gprn()
        if binary is None:
            raise FileNotFoundError(
                "gprn was not found under GPR_NATIVE_BUILD or /src/runtime/build-native"
            )
        package = getattr(base, "package", None)
        if package is None:
            raise FileNotFoundError("the GPRidge arm needs calculator.package, the UMA .pt2 path")
        box = molecular_box(base)
        if _real_driver(binary) and not _engine_folders(binary):
            raise FileNotFoundError(
                "libuma_engine.so was not found via GPR_UMA_ENGINE or GPR_NATIVE_BUILD"
            )
        work = Path(work)
        work.mkdir(parents=True, exist_ok=True)
        _clear_stale_outputs(work)
        reactant_path, product_path = _write_endpoints(reactant, product, work, box)
        if panel == "birkholz":
            write_environment_types(work, reactant_path, product_path)
        command = band_command(
            binary, reactant_path, product_path, package, charge, spin, seed, work, panel
        )
        started = time.monotonic()
        rc, stdout, stderr, timed_out = run_bounded(
            _launch(command), work, _search_env(), WALL_S
        )
        wall = time.monotonic() - started
        band_text = stdout + "\n" + stderr
        counted = _counted_text(stdout, stderr)
        calls = oracle_calls(counted)
        if calls is not None and _ORACLE.search(counted) is None:
            bound = "; the gprn oracle count is a lower bound"
        band = work / "band.con"
        certificate = 0
        if panel == "birkholz":
            # gprn prints the oracle line before band.con. A log write,
            # a missing band file, or the parent wall keeps those calls.
            # A wall before that line keeps the flushed progress count.
            try:
                (work / "gprn.out").write_text(stdout)
                (work / "gprn.err").write_text(stderr)
            except DimerExit:
                raise
            except Exception as exc:
                if timed_out:
                    raise DimerExit(
                        "GPRidge wall ended before the Birkholz dimer" + bound, calls, wall
                    ) from exc
                raise DimerExit(str(exc) + bound, calls, wall) from exc
            if timed_out:
                raise DimerExit(
                    "GPRidge wall ended before the Birkholz dimer" + bound, calls, wall
                )
            if calls is None or bound:
                raise DimerExit(
                    f"gprn return {rc} printed no Oracle calls (to convergence)" + bound,
                    calls,
                    wall,
                )
            if not band.is_file():
                raise DimerExit("gprn wrote no band.con", calls, wall)
            if rc not in (0, 2):
                raise DimerExit(
                    f"gprn return {rc} is not a Birkholz band seed", calls, wall
                )
            chosen, counter, calls, wall, reason, dimer_text = _birkholz_dimer(
                reactant,
                reactant_path,
                package,
                charge,
                spin,
                seed,
                work,
                band_text,
                calls,
                started,
                base,
            )
            certificate = native_certificate_calls(dimer_text)
        else:
            (work / "gprn.out").write_text(stdout)
            (work / "gprn.err").write_text(stderr)
            if calls is None or bound:
                raise RuntimeError(
                    f"gprn return {rc} timed_out={timed_out} "
                    "printed no Oracle calls (to convergence)"
                )
            if not band.is_file():
                raise RuntimeError("gprn wrote no band.con")
            chosen, counter = _score_con(band, reactant, base)
            reason = "GPRidge wall" if timed_out else f"gprn return code {rc}"
        try:
            row = _finish(
                panel,
                chosen,
                counter,
                calls,
                wall,
                False,
                reason,
                geometry_note=note,
                library=library,
                threshold_note=(
                    f"Protocol force is {FMAX_EV_A:.4f} eV/A. "
                    "optimizer_stopped is that check, not the "
                    + ("gprd" if panel == "birkholz" else "gprn")
                    + " return code."
                ),
            )
        except Exception as exc:
            if panel != "birkholz":
                raise
            raise DimerExit(str(exc), calls, wall, certificate) from exc
        row["validation_calls"] = int(row["validation_calls"]) + int(certificate)
        return row
    except DimerExit as exc:
        row = _failed(exc, exc.wall, exc.calls, geometry_note=note, library=library)
        row["validation_calls"] = int(exc.validation)
        return row
    except Exception as exc:
        row = _failed(exc, wall, calls, geometry_note=note, library=library)
        row["stop_reason"] += bound
        return row
