#!/usr/bin/env bash
#SBATCH --job-name=gpr-environment-kernel
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin environment-kernel
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/benchmark_environment_kernel.cpp"
if [[ ${GPR_ENVIRONMENT_MPI:-false} == true ]]; then
    for ranks in 1 2 4 8; do
        mpiexec -n "$ranks" --map-by "pe-list=${GPR_MPI_CPU_LIST:-8,9,10,11,12,13,14,15}:ordered" \
            --bind-to core --report-bindings "$output/basis_operations" "$output/matrices-np$ranks.bin" --mpi \
            > "$output/np$ranks.json" 2> "$output/np$ranks.bindings.log"
    done
elif [[ ${GPR_ENVIRONMENT_THREADS:-false} == true ]]; then
    for threads in 1 2 4 8; do
        "$output/basis_operations" "$output/matrices-threads$threads.bin" \
            --threads="$threads" --features=4096 --configurations=24 \
            > "$output/threads$threads.json"
    done
else
    "$output/basis_operations" "$output/matrices.bin" > "$output/measurements.json"
fi
