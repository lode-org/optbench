#!/usr/bin/env bash
#SBATCH --job-name=gpr-inverse-access
#SBATCH --partition=cpu
#SBATCH --ntasks=6
#SBATCH --cpus-per-task=2
#SBATCH --hint=nomultithread
#SBATCH --mem=2G
#SBATCH --time=00:15:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin inverse-access "$@"
python - > "$output/allocation.json" <<'PY'
import json
import os
from pathlib import Path

cpus = []
for cpu in sorted(os.sched_getaffinity(0)):
    topology = Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
    cpus.append({
        "cpu": cpu,
        "socket": int((topology / "physical_package_id").read_text()),
        "core": int((topology / "core_id").read_text()),
    })
physical_cores = len({(cpu["socket"], cpu["core"]) for cpu in cpus})
print(json.dumps({"cpus": cpus, "physical_cores": physical_cores}, indent=2))
if physical_cores < 6:
    raise RuntimeError("inverse-access benchmark requires six physical cores")
PY
python "$repro/scripts/build_basis_benchmark.py" \
    "$repro/analysis/mpi/benchmark_inverse_access.cpp"
for ranks in 1 4 6; do
    mpiexec -np "$ranks" --map-by core:PE=1 --bind-to core "$output/basis_operations" \
        > "$output/measurements-np$ranks.jsonl"
    cat "$output/measurements-np$ranks.jsonl"
done
