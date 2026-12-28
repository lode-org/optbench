#!/usr/bin/env bash
#SBATCH --job-name=gpr-fit-bounds
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:10:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_environment.sh"
: "${GPR_CHECK_BUILD_PARENT:?}"
: "${GPR_SOURCE_ARCHIVE:?}"
: "${GPR_SOURCE_SHA256:?}"
: "${GPR_SOURCE_REVISION:?}"
: "${GPR_LINK_RUNTIME:?}"
out="$GPR_REPRO_ROOT/results/native-validation/bounds-${GPR_SOURCE_REVISION:0:9}-${SLURM_JOB_ID}"
build="$GPR_CHECK_BUILD_PARENT/$GPR_SOURCE_REVISION-$SLURM_JOB_ID"
mkdir -p "$out" "$build"
printf '%s  %s\n' "$GPR_SOURCE_SHA256" "$GPR_SOURCE_ARCHIVE" | sha256sum --check
python "$GPR_REPRO_ROOT/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$build/source"
# The adapter and its callback boundary compile from the requested revision;
# the pinned runtime supplies the rgmin C ABI and unchanged prior primitives.
"$CXX" -std=c++20 -O2 -DUSE_RGMIN -I"$build/source" \
    -I"$build/source/subprojects/rgmin/include" \
    -I"$build/source/subprojects/rgmin/tests/support" -isystem "$CONDA_PREFIX/include/eigen3" \
    "$GPR_REPRO_ROOT/tests/rgmin_persistent_bounds.cpp" \
    "$build/source/gpr/ml/RgminObjective.cpp" \
    -L"$GPR_LINK_RUNTIME/lib" -lgpr_optim \
    -Wl,-rpath,"$GPR_LINK_RUNTIME/lib" -Wl,-rpath-link,"$GPR_LINK_RUNTIME/lib" \
    -o "$build/check-bounds" > "$out/build.log" 2>&1
python "$GPR_REPRO_ROOT/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$build/source" --verify
sha256sum "$GPR_SOURCE_ARCHIVE" "$GPR_LINK_RUNTIME/lib/libgpr_optim.so" \
    "$GPR_REPRO_ROOT/tests/rgmin_persistent_bounds.cpp" "$build/check-bounds" > "$out/inputs.sha256"
export LD_LIBRARY_PATH="$GPR_LINK_RUNTIME/lib:$LD_LIBRARY_PATH"
code=0
"$build/check-bounds" > "$out/result.json" 2> "$out/stderr.log" || code=$?
printf '%s\n' "$code" > "$out/status.txt"
cat "$out/result.json"
exit "$code"
