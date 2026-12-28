#!/usr/bin/env bash
#SBATCH --job-name=gpr-calibration-diagonal
#SBATCH --partition=cpu
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin calibration-diagonal "$@"
python - > "$output/allocation.json" <<'PYTOPOLOGY'
import json
import os
from pathlib import Path
cores = set()
for cpu in os.sched_getaffinity(0):
    topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    cores.add((int((topology / "physical_package_id").read_text()),
               int((topology / "core_id").read_text())))
print(json.dumps({"cpus": sorted(os.sched_getaffinity(0)),
                  "physical_cores": len(cores)}, indent=2))
assert len(cores) >= 8, "eight MPI ranks require eight allocated physical cores"
PYTOPOLOGY
python "$repro/scripts/build_basis_benchmark.py" \
    "$repro/analysis/mpi/benchmark_inverse_diagonal.cpp"
for ranks in 1 2 4 8; do
    mpiexec -np "$ranks" --map-by core:PE=1 --bind-to core "$output/basis_operations" \
        > "$output/measurements-np$ranks.jsonl"
    cat "$output/measurements-np$ranks.jsonl"
done
