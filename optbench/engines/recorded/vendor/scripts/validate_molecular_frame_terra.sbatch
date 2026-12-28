#!/usr/bin/env bash
#SBATCH --job-name=gpr-molecular-frame
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:02:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin molecular-frame "$@"
build="$source_root/${GPR_BUILD_DIR:-build-native}"
"$CXX" -std=c++20 -O2 -I "$source_root/subprojects/rgpot/CppCore" \
    "$source_root/subprojects/rgpot/CppCore/tests/MolecularFrameTest.cc" \
    -o "$build/molecular_frame_test"
"$build/molecular_frame_test"
