#!/usr/bin/env bash
#SBATCH --job-name=gprd-regularization
#SBATCH --partition=any_cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin gpr "$@"
cd "$source_root"
build=${GPR_BUILD_DIR:-build-native}
sha256sum main.cpp tests/gpr/GprdCliTest.cpp gpr/ml/gp/CovarianceAssembly.cpp > "$output/source-files.sha256"
cp "$build/meson-info/intro-buildoptions.json" "$output/build-options.json"
ninja -C "$build" -j "$SLURM_CPUS_PER_TASK" test_gprd_cli gprd
sha256sum "$build/gprd" "$build/libgpr_optim.so" "$build/test_gprd_cli" > "$output/binaries.sha256"
status=0
"$build/test_gprd_cli" --gtest_output="json:$output/tests.json" "$@" || status=$?
if [[ ${GPR_CHECK_NUGGET_PROOF:-false} == true ]]; then
    python scripts/derive_principled_nugget.py > "$output/nugget-proof.txt" 2>&1 || status=$?
fi
exit "$status"
