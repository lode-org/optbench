#!/usr/bin/env bash
#SBATCH --job-name=gpr-aoti-publication
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=2G
#SBATCH --time=00:02:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin aoti-publication "$@"
"$CXX" -std=c++20 -O2 -pthread -I "$source_root/subprojects/rgpot/CppCore" \
    "$source_root/subprojects/rgpot/CppCore/tests/AotiPublicationTest.cc" \
    -o "$output/aoti_publication_test"
"$output/aoti_publication_test"
