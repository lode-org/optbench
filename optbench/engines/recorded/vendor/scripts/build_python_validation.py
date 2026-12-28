#!/usr/bin/env python3
"""Build and stage the native Python extension inside a validation allocation."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

source, build, output = map(lambda value: Path(value).resolve(), sys.argv[1:4])
jobs = sys.argv[4]
subprocess.run(["meson", "configure", str(build), "-Dwith_python=true"], check=True)
subprocess.run(["ninja", "-C", str(build), "-j", jobs, "build.ninja"], check=True)
targets = json.loads(subprocess.check_output(
    ["meson", "introspect", "--targets", str(build)], text=True))
modules = [Path(filename) for target in targets
           if target["type"] == "shared module"
           for filename in target["filename"]
           if Path(filename).name.startswith("_core.")]
if len(modules) != 1:
    raise RuntimeError(f"Expected one native Python module, found {modules}")
module = modules[0].resolve()
runtime_library_dirs = sorted({
    str(Path(filename).resolve().parent)
    for target in targets
    for filename in target.get("filename", [])
    if Path(filename).suffix in {".so", ".dylib", ".dll"}
})
subprocess.run(["ninja", "-C", str(build), "-j", jobs,
                str(module.relative_to(build))], check=True)
stage = output / "python" / "gpr_optim"
shutil.copytree(source / "python" / "gpr_optim", stage,
                ignore=shutil.ignore_patterns("__pycache__", "*.pyc", "*.so"))
shutil.copy2(module, stage / module.name)
record = {"source": str(module), "staged": str(stage / module.name),
          "sha256": hashlib.file_digest(module.open("rb"), "sha256").hexdigest(),
          "runtime_library_dirs": runtime_library_dirs}
(output / "python-extension.json").write_text(json.dumps(record, indent=2) + "\n")
shutil.copy2(build / "meson-info" / "intro-buildoptions.json",
             output / "build-options.json")
