#!/usr/bin/env bash
set -euo pipefail
export GPR_REPRO_ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
export GPR_SOURCE_ROOT="${GPR_SOURCE_ROOT:-$(dirname -- "$GPR_REPRO_ROOT")/gpr_optim}"
export GPR_ENV_PREFIX="$GPR_SOURCE_ROOT/.pixi/envs/scalapack"
export GPR_BUILD_DIR="$GPR_SOURCE_ROOT/build-terra-current"
export GPR_BUILD_JOBS=3 GPR_REFRESH_DEPENDENCIES=true
export TMPDIR=/var/lib/builds/tmp
export RGSADDLE_LIBRARY="$GPR_REPRO_ROOT/software/fit-5a274c15b/build-native/lib/librgsaddle.so"
export GPR_SOURCE_REVISION=${GPR_SOURCE_REVISION:-f0927fd180e0cfa4521f8a41f07e19e3f263291b}
export GPR_SOURCE_ARCHIVE=${GPR_SOURCE_ARCHIVE:-$GPR_REPRO_ROOT/software/source-stdpar-f0927fd18.tar.gz}
export GPR_SOURCE_SHA256=${GPR_SOURCE_SHA256:-b70706ed0dd64dbbf61a8849e93e92f659a59bf2e63c2460a910feae9355743f}
export GPR_VALIDATION_ID=${GPR_VALIDATION_ID:-terra-stdpar-f0927fd18}
exec bash "$GPR_REPRO_ROOT/scripts/validate_native_terra.sbatch" test_local_executor test_environment_gpu_executor test_environment_kernel_work test_kernel_operator test_mpi_communicator test_mpi_communicator_np4 test_gpr test_dimer test_atomic_dimer test_dimer_recovery_np4 test_gpneb openblas_cblas_hidden test_gprd_cli test_gprn_cli
