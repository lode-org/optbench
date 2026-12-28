#!/usr/bin/env bash
#SBATCH --job-name=gpr-uma-parity
#SBATCH --partition=any_cpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
export PATH="$prefix/bin:$PATH"
export LD_LIBRARY_PATH="$prefix/lib:${LD_LIBRARY_PATH:-}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
exec srun --ntasks=1 --cpus-per-task=1 --hint=nomultithread --cpu-bind=verbose \
    "${GPR_EXPORT_PYTHON:?}" "$repro/scripts/compare_uma_packages.py" \
    --exporter "${GPR_UMA_EXPORTER:?}" --original "${GPR_ORIGINAL_UMA:?}" \
    --rebuilt "${GPR_REBUILT_UMA:?}" --box 30 \
    --geometry "$repro/data/birkholz/geom/14_hydro.xyz" \
    --geometry "$repro/data/birkholz/endpoints/14_hydro/reactant.con" \
    --geometry "$repro/data/birkholz/endpoints/14_hydro/product.con" \
    --output "$repro/results/uma-package-parity-${SLURM_JOB_ID:?}.json"
