#!/usr/bin/env bash
#SBATCH --job-name=kappa-operator-build
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin kappa-operator "$@"
"$CXX" -std=c++17 -O2 -Wall -Wextra -Werror -shared -fPIC \
    -I "$source_root" "$repro/analysis/capture_kappa_operator.cpp" \
    -L "${GPR_RUNTIME_DIR:?}/lib" -Wl,--no-as-needed -l:librgsaddle.so \
    -Wl,--as-needed -ldl -Wl,-rpath,'$ORIGIN' -o "$output/libkappa_capture.so"
sha256sum "$output/libkappa_capture.so" > "$output/library.sha256"
readelf -d "$output/libkappa_capture.so" > "$output/library.dynamic.txt"
