#!/usr/bin/env bash
#SBATCH --job-name=gpr-mpi-profiler
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin mpi-profiler "${GPR_MPIP_INSTALLER:?Set GPR_MPIP_INSTALLER}"
export PIXI_PROJECT_ROOT="$repro"
export GPR_MPIP_VERSION="${GPR_MPIP_VERSION:-3.5}"
export GPR_MPIP_PREFIX="${GPR_MPIP_PREFIX:-$repro/software/mpiP-$GPR_MPIP_VERSION-bfd}"
export GPR_MPIP_SOURCE_ROOT="$output/source"
export GPR_MPIP_JOBS="$SLURM_CPUS_PER_TASK"
bash "$GPR_MPIP_INSTALLER"
sha256sum "$GPR_MPIP_PREFIX/lib/libmpiP.so" > "$output/library.sha256"
ldd "$GPR_MPIP_PREFIX/lib/libmpiP.so" > "$output/dependencies.txt"
if rg -q 'not found' "$output/dependencies.txt"; then
    cat "$output/dependencies.txt" >&2
    exit 1
fi
