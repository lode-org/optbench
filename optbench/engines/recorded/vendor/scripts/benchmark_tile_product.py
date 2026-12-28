"""Check exact tile products and measure them with recorded production flags."""

import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess

source = Path(os.environ["GPR_SOURCE_ROOT"])
repro = Path(os.environ["GPR_REPRO_ROOT"])
output = Path(os.environ["GPR_VALIDATION_OUTPUT"])
build = Path(os.environ["GPR_BUILD_DIR"])
entries = json.loads((build / "compile_commands.json").read_text())
entry = next(item for item in entries if item["file"].endswith("gpr/ml/gp/StableBasis.cpp"))
arguments = entry.get("arguments") or shlex.split(entry["command"])
original = Path(entry["directory"], entry["file"]).resolve()
flags = []
iterator = iter(arguments[1:])
for argument in iterator:
    if argument in ("-o", "-MF", "-MT", "-MQ"):
        next(iterator)
    elif argument in ("-MD", "-MMD", "-MP", "-c"):
        continue
    elif not argument.startswith("-") and Path(entry["directory"], argument).resolve() == original:
        continue
    else:
        flags.append(argument)
isolated_source = source / "gpr/linalg/CanonicalTileKernels.cpp"
isolated = isolated_source.exists()
if isolated:
    flags = [argument for argument in flags if not any(
        argument == "-D" + name or argument.startswith("-D" + name + "=")
        for name in ("EIGEN_USE_BLAS", "EIGEN_USE_LAPACKE", "EIGEN_USE_MKL_ALL")
    )]
header = source / "gpr/linalg/TileProduct.h"
record = {"production_compile_entry": entry,
          "header_sha256": hashlib.sha256(header.read_bytes()).hexdigest(), "programs": []}
if isolated:
    library = output / "libgpr_canonical_tiles.so"
    command = [arguments[0], "-I" + str(source), *flags, "-fPIC", "-shared",
               "-fvisibility=hidden", "-fvisibility-inlines-hidden",
               "-DGPR_CANONICAL_TILES_BUILD", str(isolated_source), "-o", str(library)]
    row = {"name": library.name, "command": command,
           "source_sha256": hashlib.sha256(isolated_source.read_bytes()).hexdigest(),
           "header_sha256": hashlib.sha256(isolated_source.with_suffix(".h").read_bytes()).hexdigest()}
    record["programs"].append(row)
    (output / "build.json").write_text(json.dumps(record, indent=2) + "\n")
    subprocess.run(command, cwd=entry["directory"], check=True)
    row["sha256"] = hashlib.sha256(library.read_bytes()).hexdigest()
    exports = subprocess.check_output(["nm", "-D", "--defined-only", "-C", str(library)], text=True)
    (output / "tile-exports.txt").write_text(exports)
    if "Eigen::" in exports:
        raise RuntimeError("The isolated tile library exports Eigen instantiations")
    (output / "build.json").write_text(json.dumps(record, indent=2) + "\n")
for name, path, libraries in (
    ("test_tile_product", source / "tests/gpr/linalg/TileProductTest.cpp", ["-lgtest_main", "-lgtest", "-pthread"]),
    ("bench_tile_product", repro / "analysis/benchmark_tile_product.cpp", []),
):
    binary = output / name
    prefix = Path(os.environ["GPR_ENV_PREFIX"])
    tile_flags = ["-DGPR_BENCH_ISOLATED_TILES"] if isolated else []
    tile_link = ["-L" + str(output), "-Wl,-rpath," + str(output), "-lgpr_canonical_tiles"] if isolated else []
    command = [arguments[0], "-I" + str(source), *flags, *tile_flags, str(path),
               "-L" + str(prefix / "lib"), "-Wl,-rpath," + str(prefix / "lib"),
               *tile_link, *libraries, "-o", str(binary)]
    row = {"name": name, "source_sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "command": command}
    record["programs"].append(row)
    (output / "build.json").write_text(json.dumps(record, indent=2) + "\n")
    subprocess.run(command, cwd=entry["directory"], check=True)
    row["sha256"] = hashlib.sha256(binary.read_bytes()).hexdigest()
    (output / "build.json").write_text(json.dumps(record, indent=2) + "\n")
    with (output / (name + ".log")).open("w") as stream:
        subprocess.run([str(binary)], stdout=stream, stderr=subprocess.STDOUT, check=True)
    print((output / (name + ".log")).read_text(), flush=True)
