#!/usr/bin/env bash
#SBATCH --job-name=gpr-training-product-test
#SBATCH --partition=gpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --gres=gpu:1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin training-product "$@"
source "$repro/scripts/native_gpu_environment.sh"
: "${GPR_TRAINING_PRODUCT_LIB:?Set GPR_TRAINING_PRODUCT_LIB}"
build=${GPR_BUILD_DIR:-build-native}
cd "$source_root"
export LD_LIBRARY_PATH="$(dirname "$GPR_TRAINING_PRODUCT_LIB"):$LD_LIBRARY_PATH"
ninja -C "$build" -j "${SLURM_CPUS_PER_TASK:-4}" tests/test_training_product tests/test_scalapack_mpi_consistency benchmarks/bench_training_product
python "$repro/scripts/capture_native_gpu.py" > "$output/accelerator.json"
sha256sum "$build/tests/test_training_product" "$build/benchmarks/bench_training_product" "$GPR_TRAINING_PRODUCT_LIB" > "$output/programs.sha256"
"$build/tests/test_training_product" --gtest_output="xml:$output/tests.xml" 2>&1 | tee "$output/tests.log"
grep -Eq 'scheme2 calls=[1-9][0-9]*' "$output/tests.log"
for ranks in 1 4; do
    mpiexec -np "$ranks" --oversubscribe "$build/tests/test_scalapack_mpi_consistency" \
        --gtest_filter=TrainingCholeskyMPI.* 2>&1 | tee "$output/cholesky-mpi-$ranks.log"
    grep -Eq 'scheme2 calls=[1-9][0-9]*' "$output/cholesky-mpi-$ranks.log"
done
for order in 256 512 1024 2048; do
    "$build/benchmarks/bench_training_product" "$order" 5 "$GPR_TRAINING_PRODUCT_LIB" > "$output/product-$order.csv" 2> "$output/product-$order.log"
done

if [ "${GPR_NATIVE_PROFILE:-}" = nsys ]; then
    profiler=${GPR_NSYS_EXECUTABLE:-nsys}
    "$profiler" profile --trace=cuda,nvtx,osrt --sample=none --cpuctxsw=none \
        --force-overwrite=false --output="$output/training-product-nsys" \
        "$build/benchmarks/bench_training_product" 2048 5 "$GPR_TRAINING_PRODUCT_LIB" \
        > "$output/profile.log" 2>&1
    "$profiler" stats --report=cuda_gpu_mem_time_sum,cuda_gpu_kern_sum,cuda_api_sum \
        --format=csv --output="$output/training-product-profile" \
        "$output/training-product-nsys.nsys-rep"
fi
