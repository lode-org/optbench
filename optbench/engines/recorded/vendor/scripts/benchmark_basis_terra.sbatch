#!/usr/bin/env bash
#SBATCH --job-name=gpr-basis-scaling
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --exclusive
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin mpi-basis "$@"
export CUDA_VISIBLE_DEVICES=""
python "$repro/analysis/symbolic/prove_mpi_column_product.py"
python "$repro/scripts/build_basis_benchmark.py"
lscpu > "$output/cpu.txt"
for ranks in 1 2 4 8; do
    mpirun -np "$ranks" --map-by core --bind-to core --report-bindings \
        "$output/basis_operations" > "$output/ranks-$ranks.jsonl" \
        2> "$output/ranks-$ranks.stderr"
done

# Profile a separate invocation so the scaling timings exclude profiler cost.
if [[ -n "${GPR_MPIP_LIBRARY:-}" ]]; then
    test -f "$GPR_MPIP_LIBRARY"
    mkdir -p "$output/profile"
    sha256sum "$GPR_MPIP_LIBRARY" > "$output/profile/library.sha256"
    export MPIP="-f $output/profile -k 8"
    mpirun -np 8 --map-by core --bind-to core --report-bindings \
        -x "LD_PRELOAD=$GPR_MPIP_LIBRARY" -x MPIP \
        "$output/basis_operations" > "$output/profile/ranks-8.jsonl" \
        2> "$output/profile/ranks-8.stderr"
    compgen -G "$output/profile/*.mpiP" > "$output/profile/reports.txt"
fi
