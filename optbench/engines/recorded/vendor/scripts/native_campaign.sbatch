#!/usr/bin/env bash
#SBATCH --job-name=gpr-native44
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
workflow=${GPR_WORKFLOW_ROOT:-$repro}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
prefix=${GPR_ENV_PREFIX:?Set GPR_ENV_PREFIX}
build=${GPR_BUILD_DIR:?Set GPR_BUILD_DIR to the absolute native build directory}
output=${GPR_CAMPAIGN_OUTPUT:?Set GPR_CAMPAIGN_OUTPUT}
: "${RGSADDLE_LIBRARY:?Set RGSADDLE_LIBRARY}"
export PATH="$prefix/bin:$HOME/.local/bin:/usr/bin:$PATH"
# Set library pools before Python imports the oracle or the native GP.
thread_counts=$(python - "${GPR_CAMPAIGN_MANIFEST:-$repro/umaRuns/config/native_baker_birkholz.json}" "$workflow/umaRuns/workflow/scripts" <<'PYTHREADS'
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[2])
from native_inputs import native_thread_environment
settings = native_thread_environment(json.loads(Path(sys.argv[1]).read_text()))
print(settings['OPENBLAS_NUM_THREADS'], settings['RAYON_NUM_THREADS'],
      settings.get('OPENBLAS_THREAD_TIMEOUT', '0'))
PYTHREADS
)
read -r blas_threads descriptor_threads blas_timeout <<< "$thread_counts"
export OMP_NUM_THREADS="$blas_threads" OPENBLAS_NUM_THREADS="$blas_threads" MKL_NUM_THREADS="$blas_threads"
export RAYON_NUM_THREADS="$descriptor_threads"
export OPENBLAS_THREAD_TIMEOUT="$blas_timeout"
# The hyperparameter gradient contracts its blocks densely against the
# cached inverse on one rank (verified equal to the entrywise sum to 1e-14
# per evaluation; the two differ at rounding order). The binary keeps the
# entrywise path as its default; the campaign opts in for the refit cost.
export GPR_GRADIENT_DENSE=1
export CONDA_PREFIX="$prefix"
purelib=$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
export LD_LIBRARY_PATH="$build/lib:$prefix/lib:$purelib/torch/lib:${LD_LIBRARY_PATH:-}"
export OPAL_PREFIX="$prefix"
runner=(srun --overlap --ntasks=1 --cpus-per-task="${SLURM_CPUS_PER_TASK:-1}"
        --hint=nomultithread --cpu-bind=verbose python)
mpi_args=()
if [ -n "${GPR_MPI_RANKS:-}" ]; then
    mpi_args=(--mpi-ranks "$GPR_MPI_RANKS")
    # The controller retains the batch allocation; each native MPI launch
    # creates its own srun step with the requested ranks and CPU binding.
    runner=(python)
fi
if [ -n "${GPR_GPU_PREFIX:-}${GPR_ENVIRONMENT_GPU_LIBRARY:-}${GPR_KERNEL_FLOAT_LIB:-}${GPR_TRAINING_PRODUCT_LIB:-}" ]; then
    source "$workflow/scripts/native_gpu_environment.sh"
    export CUDA_DEVICE_ORDER=PCI_BUS_ID
    if [ -z "${GPR_MPI_RANKS:-}" ]; then
        runner=(srun --overlap --ntasks=1 --cpus-per-task="${SLURM_CPUS_PER_TASK:-1}"
                --hint=nomultithread --cpu-bind=verbose
                --gpus-per-task=1 --gpu-bind=single:1 python)
    fi
else
    export CUDA_VISIBLE_DEVICES=""
fi
index="${1:-${SLURM_ARRAY_TASK_ID:?Pass a cell index or use a Slurm array}}"
exec "$repro/h2h/optbench_launch.sh" native-case "$output/optbench-native-$index.json" "${runner[*]}" -- \
    --index "$index" \
    --manifest "${GPR_CAMPAIGN_MANIFEST:-$repro/umaRuns/config/native_baker_birkholz.json}" \
    --params "${GPR_CAMPAIGN_PARAMS:-$repro/umaRuns/params/birkholz_dimer.toml}" \
    --data "$repro/data" --build "$build" --output "$output" "${mpi_args[@]}" \
    --timeout "${GPR_STAGE_TIMEOUT:-14400}" \
    --case-timeout "${GPR_CASE_TIMEOUT:-0}" --resume
