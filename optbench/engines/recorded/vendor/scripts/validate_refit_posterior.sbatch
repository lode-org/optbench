#!/usr/bin/env bash
#SBATCH --job-name=gpr-refit-order
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin refit-order "$@"
cd "$source_root"
build=${GPR_BUILD_DIR:-build-native}
sha256sum gpr/AtomicDimer.cpp tests/gpr/AtomicDimerTest.cpp tests/gpr/AtomicDimerTest.h > "$output/source-files.sha256"
meson setup --reconfigure "$build"
ninja -C "$build" -j "${GPR_BUILD_JOBS:-2}" tests/test_atomic_dimer
sha256sum --check "$output/source-files.sha256"
sha256sum "$build/libgpr_optim.so" "$build/tests/test_atomic_dimer" > "$output/binaries.sha256"
status=0
python "$repro/analysis/verify_refit_posterior.py" || status=$?
"$build/tests/test_atomic_dimer" "$@" --gtest_output="json:$output/test_atomic_dimer.json" || status=$?
sha256sum --check "$output/source-files.sha256" || status=$?
exit "$status"
