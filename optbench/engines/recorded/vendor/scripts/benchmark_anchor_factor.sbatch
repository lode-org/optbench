#!/usr/bin/env bash
#SBATCH --job-name=gpr-anchor-factor
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=12G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin anchor-factor
python "$repro/scripts/build_basis_benchmark.py" "$repro/analysis/mpi/benchmark_anchor_factor.cpp"
for ranks in 1 2 4 8; do
    srun --mpi=pmix --overlap --ntasks="$ranks" --cpus-per-task=1 \
        --hint=nomultithread --cpu-bind=verbose "$output/basis_operations" 2112 \
        > "$output/np$ranks.jsonl" 2> "$output/np$ranks.bindings.log"
done
