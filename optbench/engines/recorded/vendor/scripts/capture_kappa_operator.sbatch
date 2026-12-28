#!/usr/bin/env bash
#SBATCH --job-name=kappa-operator
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
prefix=${GPR_ENV_PREFIX:?}
build=${GPR_BUILD_DIR:?}
export PATH="$prefix/bin:$HOME/.local/bin:/usr/bin:$PATH"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CONDA_PREFIX="$prefix" OPAL_PREFIX="$prefix" CUDA_VISIBLE_DEVICES=""
purelib=$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
export LD_LIBRARY_PATH="$build/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
exec python "${GPR_REPRO_ROOT:?}/analysis/capture_kappa_operator.py" "$@"
