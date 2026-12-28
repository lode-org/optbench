#!/usr/bin/env bash
set -euo pipefail
repro=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
export GPR_SOURCE_ROOT="$(dirname -- "$repro")/gpr_optim"
source "$repro/scripts/native_source_lock.sh"
source "$repro/scripts/run_mean_product_validation_terra.sh"
bash "$repro/scripts/benchmark_fitted_environment_mean.sbatch"
if [[ ${GPR_BENCH_ENVIRONMENT_ASSEMBLY:-false} == true ]]; then
    bash "$repro/scripts/benchmark_environment_kernel.sbatch"
fi
