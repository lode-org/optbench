#!/usr/bin/env bash
#SBATCH --job-name=gpr-gpu-signal
#SBATCH --partition=gpu-8xA100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --hint=nomultithread
#SBATCH --gres=gpu:1
#SBATCH --mem=24G
#SBATCH --time=00:10:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
prefix=${GPR_ENV_PREFIX:?}
runtime=${GPR_BUILD_DIR:?}
export PATH="$prefix/bin:$PATH" OPAL_PREFIX="$prefix"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=4
purelib=$("$prefix/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
export LD_LIBRARY_PATH="$runtime/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
exec srun --mpi=pmix --ntasks=1 --cpus-per-task=4 --hint=nomultithread --cpu-bind=verbose \
    "$prefix/bin/python" "$repro/scripts/diagnose_native_gpu_signal.py" \
    --argv "${GPR_RECORDED_ARGV:?}" --output "$repro/results/native-gpu-signal-${SLURM_JOB_ID:?}" \
    --debugger "${GPR_GPU_DEBUGGER:?}"
