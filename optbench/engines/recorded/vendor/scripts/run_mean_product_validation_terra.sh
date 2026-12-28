#!/usr/bin/env bash
set -euo pipefail
export GPR_REPRO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export GPR_SOURCE_ROOT="$(dirname -- "$GPR_REPRO_ROOT")/gpr_optim"
export GPR_ENV_PREFIX="$GPR_SOURCE_ROOT/.pixi/envs/scalapack"
export GPR_BUILD_DIR=build-terra-current
export GPR_BUILD_JOBS=3 GPR_REFRESH_DEPENDENCIES=true TMPDIR=/var/lib/builds/tmp
export RGSADDLE_LIBRARY="$GPR_REPRO_ROOT/software/fit-5a274c15b/build-native/lib/librgsaddle.so"
: "${GPR_SOURCE_ARCHIVE:?}" "${GPR_SOURCE_REVISION:?}" "${GPR_SOURCE_SHA256:?}" "${GPR_VALIDATION_ID:?}"
bash "$GPR_REPRO_ROOT/scripts/validate_native_terra.sbatch" \
    test_public_dependency_consumer test_local_executor test_environment_gpu_executor \
    test_environment_kernel_work test_kernel_operator test_featomic_environment test_pair_cutoff \
    test_mpi_communicator test_mpi_communicator_np4 test_gpr test_dimer \
    test_atomic_dimer test_dimer_recovery_np4 test_gpneb test_ci_index_certificate openblas_cblas_hidden \
    test_gprd_cli test_gprn_cli
# The benchmark consumes the validated library without restaging the source.
unset GPR_SOURCE_ARCHIVE
bash "$GPR_REPRO_ROOT/scripts/benchmark_environment_mean.sbatch"
