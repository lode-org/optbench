#!/usr/bin/env bash
#SBATCH --job-name=gpr-python-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin python "$@"
validation_packages="$repro/software/python-validation"
export PYTHONPATH="$validation_packages${PYTHONPATH:+:$PYTHONPATH}"
if ! python -c 'import pytest; assert pytest.__version__ == "9.0.2"'; then
    python -m pip install --only-binary=:all: --target "$validation_packages" --upgrade pytest==9.0.2 packaging==25.0
fi
python - "$output" <<'PYPACKAGES'
import importlib.metadata, json, sys
from pathlib import Path
packages = ("pytest", "pluggy", "iniconfig", "packaging", "pygments", "numpy", "ase")
def installed_version(name):
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return None
Path(sys.argv[1], 'python-packages.json').write_text(json.dumps(
    {name: installed_version(name) for name in packages}, indent=2)+'\n')
PYPACKAGES
if [[ "${GPR_BUILD_PYTHON_BINDINGS:-false}" == true ]]; then
    build=${GPR_BUILD_DIR:-build-native}
    if [[ "$build" != /* ]]; then build="$source_root/$build"; fi
    python "$repro/scripts/build_python_validation.py" "$source_root" "$build" "$output" "$SLURM_CPUS_PER_TASK"
    export PYTHONPATH="$output/python:$PYTHONPATH"
    runtime_library_dirs=$(python -c 'import json, sys; print(":".join(json.load(open(sys.argv[1]))["runtime_library_dirs"]))' "$output/python-extension.json")
    export LD_LIBRARY_PATH="${runtime_library_dirs:+${runtime_library_dirs}:}$build${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    python - "$output" <<'PYIMPORT'
import json
from pathlib import Path
import sys
import gpr_optim._core as core
record = json.loads(Path(sys.argv[1], 'python-extension.json').read_text())
assert Path(core.__file__).resolve() == Path(record['staged']).resolve()
print('Imported validated extension:', core.__file__)
PYIMPORT
fi
cd "$source_root"
python -m pytest -q -p no:cacheprovider "$@"
