"""Build the fixed-input MPI benchmark with the production compile flags."""

import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

source = Path(os.environ["GPR_SOURCE_ROOT"])
repro = Path(os.environ["GPR_REPRO_ROOT"])
output = Path(os.environ["GPR_VALIDATION_OUTPUT"])
build = source / os.environ.get("GPR_BUILD_DIR", "build-native")
entries = json.loads((build / "compile_commands.json").read_text())
entry = next(e for e in entries if e["file"].endswith("gpr/ml/gp/StableBasis.cpp"))
arguments = entry.get("arguments") or shlex.split(entry["command"])
compiler_source = Path(entry["directory"], entry["file"]).resolve()
benchmark = (Path(sys.argv[1]).resolve() if len(sys.argv) > 1
             else repro / "analysis/mpi/benchmark_basis_operations.cpp")
obj = output / "basis_operations.o"
command = []
iterator = iter(arguments)
for argument in iterator:
    if argument in ("-o", "-MF", "-MT", "-MQ"):
        next(iterator)
    elif argument in ("-MD", "-MMD", "-MP"):
        continue
    elif (
        not argument.startswith("-")
        and Path(entry["directory"], argument).resolve() == compiler_source
    ):
        command.append(str(benchmark))
    else:
        command.append(argument)
command += ["-o", str(obj)]
binary = output / "basis_operations"
link_lines = subprocess.check_output(
    ["ninja", "-C", str(build), "-t", "commands", "tests/test_scalapackbackend"],
    text=True,
).splitlines()
production_link = shlex.split(link_lines[-1])
if (
    "-o" not in production_link
    or production_link[production_link.index("-o") + 1] != "tests/test_scalapackbackend"
):
    raise RuntimeError("production link command has an unexpected output")
production_origin = str(build / "tests")
link = []
inserted_object = False
iterator = iter(production_link)
for argument in iterator:
    if argument == "-o":
        next(iterator)
        link.extend(["-o", str(binary)])
    elif argument.endswith(".o"):
        if not inserted_object:
            link.append(str(obj))
            inserted_object = True
    else:
        link.append(
            argument.replace("${ORIGIN}", production_origin).replace(
                "$ORIGIN", production_origin
            )
        )
if not inserted_object:
    raise RuntimeError("production link command has no replaceable object")

record = {
    "compile": command,
    "link": link,
    "directory": entry["directory"],
    "source_sha256": hashlib.sha256(benchmark.read_bytes()).hexdigest(),
    "backend_sha256": hashlib.sha256(
        (source / "gpr/linalg/ScalapackBackend.h").read_bytes()
    ).hexdigest(),
}
(output / "build.json").write_text(json.dumps(record, indent=2) + "\n")
subprocess.run(command, cwd=entry["directory"], check=True)
subprocess.run(link, cwd=entry["directory"], check=True)
record["binary_sha256"] = hashlib.sha256(binary.read_bytes()).hexdigest()
record["dependencies"] = subprocess.check_output(["ldd", str(binary)], text=True)
if "not found" in record["dependencies"]:
    raise RuntimeError("benchmark has unresolved shared libraries")
gp_libraries = [Path(line.split()[2]) for line in record["dependencies"].splitlines()
                if line.strip().startswith("libgpr_optim.so =>")]
if len(gp_libraries) != 1:
    raise RuntimeError("benchmark must resolve one production GP library")
record["gp_library"] = str(gp_libraries[0])
with gp_libraries[0].open("rb") as stream:
    record["gp_library_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()

(output / "build.json").write_text(json.dumps(record, indent=2) + "\n")
