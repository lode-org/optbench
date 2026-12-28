#!/usr/bin/env bash
#SBATCH --job-name=gpr-native-gpu
#SBATCH --partition=gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --gres=gpu:1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
if [ "${SLURM_STEP_ID:-batch}" = batch ]; then
    exec srun --ntasks=1 --gpus-per-task=1 --gpu-bind=single:1 \
        bash "$repro/scripts/test_native_gpu_terra.sbatch"
fi
build=${GPR_BUILD_DIR:-$source_root/build-native}
source "$repro/scripts/native_environment.sh"
cd "$source_root"
purelib=$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
export LD_LIBRARY_PATH="$build/lib:$LD_LIBRARY_PATH:$purelib/torch/lib"
source "$repro/scripts/native_gpu_environment.sh"
export OPAL_PREFIX="$GPR_ENV_PREFIX"
export RGSADDLE_LIBRARY="$build/lib/librgsaddle.so"
log_dir="$repro/results/native-gpu-tests/${SLURM_JOB_ID:?Slurm allocation required}"
mkdir -p "$log_dir"
nvidia-smi > "$log_dir/device.txt"
python "$repro/scripts/capture_native_gpu.py" > "$log_dir/accelerator.json"
sha256sum "$build/tests/test_cusolver_eigh" > "$log_dir/binary.sha256"
python - "$log_dir/accelerator.json" > "$log_dir/cuda.sha256" <<'PYHASH'
import json,sys
from pathlib import Path
record = json.loads(Path(sys.argv[1]).read_text())
for item in record['cuda_libraries'].values():
    print(item['sha256'], item['path'])
PYHASH
"$build/tests/test_cusolver_eigh" \
    --gtest_filter=CusolverEighTest.MatchesEigenReference \
    --gtest_output="xml:$log_dir/cusolver.xml" 2>&1 | tee "$log_dir/cusolver.log"
grep -Eq 'cudaGetDeviceCount rc=0 count=1 -> GPU path armed' "$log_dir/cusolver.log"
grep -Fq '[CusolverEigh] cuSOLVER syevd active on GPU' "$log_dir/cusolver.log"
if grep -Eq 'GPU eigensolve FAILED|\[  SKIPPED \]' "$log_dir/cusolver.log"; then
    echo 'GPU numerical verification did not execute successfully.' >&2
    exit 1
fi
for program in test_stable_basis test_stable_basis_nd test_gpr test_scg; do
    arguments=()
    case "$program" in
        test_gpr|test_scg) arguments=(--gtest_output="xml:$log_dir/$program.xml") ;;
    esac
    "$build/tests/$program" "${arguments[@]}" \
        2>&1 | tee "$log_dir/$program.log"
done
