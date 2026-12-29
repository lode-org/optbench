"""Validate the complete input set before a native chemistry run."""

import hashlib
from pathlib import Path


def native_input_paths(data: Path, case: dict) -> list[Path]:
    endpoint = data / case["endpoints"]
    paths = [
        data / case["model"],
        data / case["reference"],
        endpoint / "reactant.con",
        endpoint / "product.con",
    ]
    if case.get("validation_model"):
        # The CPU package the independent validation evaluates when the
        # search itself uses a package traced for another device.
        paths.append(data / case["validation_model"])
    if case.get("environment_types"):
        paths.append(data / case["environment_types"])
    if case.get("dimer_seed"):
        seed = data / case["dimer_seed"]["directory"]
        paths.extend(seed / name for name in ("pos.con", "direction.dat", "guess.json"))
    return paths


def verify_runtime_hashes(root: Path, files: dict) -> None:
    """Reject a packaged runtime whose files do not match runtime.json.

    One file at a time. The pipeline clock includes this read, and the
    publication comparison uses that serial cost.
    """
    for name, entry in files.items():
        with (root / name).open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != entry["sha256"]:
            raise ValueError(f"native runtime changed: {name}")


def validate_native_inputs(data: Path, cases: list[dict]) -> dict[str, str]:
    """Return the measured digests of every input, including inactive case data."""
    missing = [
        f"{case['label']}: {path}"
        for case in cases
        for path in native_input_paths(data, case)
        if not path.is_file()
    ]
    if missing:
        raise FileNotFoundError(
            "native campaign inputs are missing:\n" + "\n".join(missing)
        )

    measured = {}
    for case in cases:
        paths = {path.relative_to(data).as_posix(): path
                 for path in native_input_paths(data, case)}
        for path in paths.values():
            if str(path) not in measured:
                with path.open("rb") as stream:
                    measured[str(path)] = hashlib.file_digest(stream, "sha256").hexdigest()
        for name, expected in case.get("input_sha256", {}).items():
            if name not in paths:
                raise ValueError(f"{case['label']}: checksum names an unknown input: {name}")
            actual = measured[str(paths[name])]
            if actual != expected:
                raise ValueError(
                    f"{case['label']}: input checksum differs: {name}; "
                    f"expected {expected}, got {actual}")
    return measured


def prepare_resume_execution(record: dict, execution: dict) -> None:
    """Assign execution to an unstarted dimer seed; validate an existing search."""
    reuse = record.get("band_reuse")
    unstarted_seed = (
        record.get("status") == "seeded"
        and isinstance(reuse, dict)
        and "source_result_sha256" in reuse
        and not any(name in record for name in ("dimer", "runtime", "native_validation"))
    )
    if unstarted_seed:
        reuse.setdefault("source_execution", dict(record["execution"]))
        record["execution"] = dict(execution)
    elif record.get("execution", {"mpi_ranks": None}) != execution:
        raise ValueError("resuming requires the same MPI execution settings")


def validate_native_environment_model(runtime: dict, configuration: dict) -> None:
    """Require the requested descriptor model in both native search stages."""
    if configuration.get("environment_residuals", False):
        for program in ("gprn", "gprd"):
            if not runtime.get("capabilities", {}).get(program, {}).get("environment_residuals", False):
                raise ValueError(f"{program} runtime lacks compiled featomic environment residuals")


def environment_gpu_arguments(runtime: dict, configuration: dict, build: Path) -> list[str]:
    """Select the packaged device kernel in both search stages."""
    if not configuration.get("environment_gpu", False):
        return []
    if not configuration.get("environment_residuals", False):
        raise ValueError("environment_gpu requires environment_residuals")
    for program in ("gprn", "gprd"):
        if not runtime.get("capabilities", {}).get(program, {}).get("environment_gpu", False):
            raise ValueError(f"{program} runtime lacks environment GPU selection")
    relative = "lib/libgpr_stdpar_environment.so"
    if relative not in runtime.get("files", {}):
        raise ValueError("runtime does not contain the environment GPU library")
    library = build / relative
    if not library.is_file():
        raise FileNotFoundError(library)
    return ["--environment-gpu-library", str(library)]


def training_product_arguments(runtime: dict, configuration: dict, build: Path,
                               stage: str | None = None) -> list[str]:
    """Select recorded Scheme II arithmetic for a search stage or allocation."""
    band = configuration.get("training_product_gpu", False)
    dimer = configuration.get("dimer_training_product_gpu", band)
    if not isinstance(band, bool) or not isinstance(dimer, bool):
        raise ValueError("training_product_gpu selections must be boolean")
    if stage not in (None, "band", "dimer"):
        raise ValueError("unknown training product stage")
    selected = (band or dimer) if stage is None else (band if stage == "band" else dimer)
    if not selected:
        return []
    for program in ("gprn", "gprd"):
        if not runtime.get("capabilities", {}).get(program, {}).get("training_product_gpu", False):
            raise ValueError(f"{program} runtime lacks training product selection")
    relative = "lib/libgpr_training_product.so"
    if relative not in runtime.get("files", {}):
        raise ValueError("runtime does not contain the training product library")
    library = build / relative
    if not library.is_file():
        raise FileNotFoundError(library)
    return ["--training-product-library", str(library)]


def native_thread_environment(configuration: dict) -> dict[str, str]:
    """Set runtime pools from the scientific settings before loading libraries."""
    kernel = configuration.get("kernel_threads", 1)
    linalg = configuration.get("linalg_threads", 1)
    if any(not isinstance(value, int) or isinstance(value, bool) or value < 1
           for value in (kernel, linalg)):
        raise ValueError("kernel_threads and linalg_threads must be positive integers")
    if kernel > 1 and linalg > 1:
        raise ValueError("parallel kernel blocks require linalg_threads=1")
    environment = {"OPENBLAS_NUM_THREADS": str(linalg), "OMP_NUM_THREADS": str(linalg),
                   "MKL_NUM_THREADS": str(linalg), "RAYON_NUM_THREADS": str(kernel)}
    if "openblas_thread_timeout" in configuration:
        timeout = configuration["openblas_thread_timeout"]
        # OpenBLAS interprets a positive timeout as a power of two and
        # clamps its exponent to [4, 30]; zero selects its compiled default.
        if (not isinstance(timeout, int) or isinstance(timeout, bool)
                or (timeout != 0 and not 4 <= timeout <= 30)):
            raise ValueError("openblas_thread_timeout must be 0 or an integer from 4 to 30")
        environment["OPENBLAS_THREAD_TIMEOUT"] = str(timeout)
    return environment


def prepare_dimer_seed(data: Path, case: dict, destination: Path, template: Path) -> dict:
    """Copy a checked supplied geometry and orientation, preserving provenance."""
    import hashlib
    import json
    import shutil
    import numpy as np
    from ase.io import read

    if case["set"] != "birkholz":
        raise ValueError("supplied dimer seeds require a single-ended case")
    selection = case["dimer_seed"]
    source = data / selection["directory"]
    hashes = {}
    for name in ("pos.con", "direction.dat", "guess.json"):
        hashes[name] = hashlib.sha256((source / name).read_bytes()).hexdigest()
        if hashes[name] != selection["sha256"].get(name):
            raise ValueError(f"dimer seed checksum differs: {source / name}")
    atoms, reference = read(source / "pos.con"), read(template)
    direction = np.loadtxt(source / "direction.dat", ndmin=2)
    metadata = json.loads((source / "guess.json").read_text())
    if (not np.array_equal(atoms.numbers, reference.numbers)
            or metadata.get("natoms") != len(atoms)):
        raise ValueError("dimer seed atom identities differ from the endpoints")
    if not np.isfinite(atoms.positions).all():
        raise ValueError("dimer seed positions must be finite")
    if (direction.shape != atoms.positions.shape or not np.isfinite(direction).all()
            or abs(np.linalg.norm(direction) - 1.0) > 1e-8):
        raise ValueError("dimer seed orientation must be a normalized Cartesian direction")
    calls = metadata.get("band_calls")
    if calls is not None and (isinstance(calls, bool) or not isinstance(calls, int) or calls < 0):
        raise ValueError("seed preparation calls must be a nonnegative integer")
    for name in ("pos.con", "direction.dat"):
        shutil.copyfile(source / name, destination / name)
    return {"source": "supplied_geometry", "directory": str(source),
            "files_sha256": hashes, "metadata": metadata,
            "preparation_method": metadata.get("source", "gp_band"),
            "calls": calls, "calls_complete": calls is not None}


def dimer_seed_arguments(case: dict, configuration: dict, band: Path) -> list:
    """Archive noise is meaningful only when importing an observation archive."""
    if case.get("dimer_seed"):
        return []
    result = ["--gp-seed-archive", band / "obs-archive"]
    if "dimer_seed_noise" in configuration:
        result.extend(["--gp-seed-noise", configuration["dimer_seed_noise"]])
    return result
