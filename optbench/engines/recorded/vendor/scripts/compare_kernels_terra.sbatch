#!/usr/bin/env bash
#SBATCH --job-name=gpr-kernel-evidence
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=01:00:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin kernel-evidence "$@"
if [ "$#" -ne 3 ]; then
    echo 'usage: compare_kernels_terra.sbatch BAND_H5 REACTANT_CON PRODUCT_CON' >&2
    exit 2
fi
comparison_python="$repro/.venvs/native-descriptors/bin/python"
"$comparison_python" -m pip install --only-binary=:all: h5py==3.14.0
"$comparison_python" - "$output" "$@" <<'PYMETA'
import hashlib, importlib.metadata, json, sys
from pathlib import Path
output, *inputs = sys.argv[1:]
packages = ['numpy', 'scipy', 'h5py', 'ase', 'featomic', 'metatensor-core']
record = {'input_sha256': {str(Path(p).resolve()): hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in inputs},
          'packages': {p: importlib.metadata.version(p) for p in packages},
          'new_oracle_calls': 0}
Path(output, 'inputs.json').write_text(json.dumps(record, indent=2)+'\n')
PYMETA
cd "$source_root"
"$comparison_python" -m unittest discover -s tests/integration -p 'test_species*.py' -v
"$comparison_python" bench/terra/compare_species_kernels.py "$@" \
    --output "$output/comparison.json" --max-rows 64 --noise-variance 2e-4
