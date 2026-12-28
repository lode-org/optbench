#!/usr/bin/env bash
#SBATCH --job-name=gpr-develop-native
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:30:00
set -euo pipefail
: "${GPR_SOURCE_REVISION:?}"
: "${GPR_REPRO_ROOT:?}"
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${GPR_RUNTIME_DIR:?}"
if [[ -n ${GPR_FROZEN_SOURCE_PARENT:-} && ${GPR_FROZEN_SOURCE_ACTIVE:-0} != 1 ]]; then
    exec bash "$GPR_REPRO_ROOT/scripts/with_frozen_native_source.sh" bash "${BASH_SOURCE[0]}" "$@"
fi
source "$GPR_REPRO_ROOT/scripts/native_source_lock.sh"
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
out="$GPR_REPRO_ROOT/results/native-validation/develop-${GPR_SOURCE_REVISION:0:9}-${SLURM_JOB_ID}"
mkdir -p "$out"
suites=(test_gpr test_scg test_additive_pair_kernel test_kernel_operator test_manifold_energy_force_kernel test_measured_curvature
        test_ci_index_certificate test_atomic_dimer test_dimer test_dimerrotrem
        test_dest_dimer_rotation test_dimer_ua test_gpneb test_outer_iter_composition_trace)
targets=()
for suite in "${suites[@]}"; do targets+=("tests/$suite"); done
targets+=(tests/test_distributed_index_certificate tests/test_mpi_communicator)
bash "$GPR_REPRO_ROOT/scripts/package_native_terra.sbatch" "${targets[@]}" \
    > "$out/build.log" 2>&1
export GPR_VALIDATION_OUTPUT="$out"
exec bash "$GPR_REPRO_ROOT/scripts/run_develop_native.sh"
