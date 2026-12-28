#!/usr/bin/env bash
#SBATCH --job-name=gpr-native-mpi
#SBATCH --partition=cpu
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --mem=8G
#SBATCH --time=00:15:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
source "$repro/scripts/native_environment.sh"
cd "$source_root"
mpirun --map-by core --bind-to core --report-bindings "$source_root/build-native/tests/test_gpr" \
    --gtest_filter=GaussianProcessRegressionTest.StreamedHssvdGradientUsesFactoredGeometry
