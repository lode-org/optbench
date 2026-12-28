#!/usr/bin/env bash
#SBATCH --job-name=gpr-uma-host-export
#SBATCH --partition=gpu-8xA100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --gres=gpu:1
#SBATCH --mem=24G
#SBATCH --time=00:30:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
export PATH="$prefix/bin:$PATH"
export LD_LIBRARY_PATH="$prefix/lib:${LD_LIBRARY_PATH:-}"
export CC="$prefix/bin/x86_64-conda-linux-gnu-cc"
export CXX="$prefix/bin/x86_64-conda-linux-gnu-c++"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export TORCHINDUCTOR_COMPILE_THREADS=4
exec srun --ntasks=1 --cpus-per-task=4 --hint=nomultithread --cpu-bind=verbose \
    "${GPR_EXPORT_PYTHON:?}" "$repro/scripts/rebuild_uma_for_host.py" \
    --manifest "${GPR_EXPORT_MANIFEST:?}" --data "$repro/data" \
    --exporter "${GPR_UMA_EXPORTER:?}" --label "${GPR_EXPORT_LABEL:?}" \
    --output "$repro/results/uma-host-export-${SLURM_JOB_ID:?}"
