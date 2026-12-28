#!/usr/bin/env bash
#SBATCH --job-name=gpr-prior-reproducer
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin gpr
cd "$source_root"
meson configure build-native -Ddebug=true
ninja -C build-native -j "$SLURM_CPUS_PER_TASK" tests/test_gpneb
cp build-native/meson-info/intro-buildoptions.json "$output/build-options.json"
sha256sum "$repro/analysis/numerics/inspect_manifold_force_prior.gdb" "$repro/scripts/inspect_manifold_force_prior_terra.sbatch" build-native/tests/test_gpneb build-native/libgpr_optim.so
gdb --batch --return-child-result --command="$repro/analysis/numerics/inspect_manifold_force_prior.gdb" --args build-native/tests/test_gpneb '--gtest_filter=GPNEBTest.GpOieClassicGlobalForcePriorHasZeroOffManifoldVariance:GPNEBTest.GpOieManifoldForcePriorHasZeroOffManifoldVariance'
