#!/usr/bin/env bash
#SBATCH --job-name=gpr-cmake-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin cmake "$@"
: "${GPR_MESON_BUILD:?Set the validated Meson dependency build}"
dependency="$GPR_MESON_BUILD/subprojects/rgmin/librgmin.so"
test -f "$dependency"
test "$(git -C "$source_root" rev-parse HEAD)" = "${GPR_SOURCE_REVISION:?Set the source revision}"
test -z "$(git -C "$source_root" status --porcelain --untracked-files=no)"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export RGSADDLE_LIBRARY="$GPR_MESON_BUILD/rgsaddle-target/release/librgsaddle.so"
for linkage in shared static; do
    build="$source_root/build/cmake-validation-$validation_id-$linkage"
    shared=OFF
    if [[ "$linkage" == shared ]]; then shared=ON; fi
    cmake -S "$source_root" -B "$build" -G Ninja \
        -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS="$shared" \
        -DGPR_OPTIM_BUILD_TESTS=ON -DGPR_OPTIM_INSTALL=OFF \
        -DGPR_OPTIM_USE_RGMIN=ON \
        -DGPR_OPTIM_RGMIN_INCLUDE_DIR="$source_root/subprojects/rgmin/include" \
        -DGPR_OPTIM_RGMIN_LIBRARY="$dependency" \
        -DGPR_OPTIM_DLPACK_INCLUDE_DIR="$source_root/subprojects/rgmin/include"
    cmake --build "$build" --parallel "${SLURM_CPUS_PER_TASK:-4}"
    ctest --test-dir "$build" --output-on-failure --parallel 1 \
        --output-junit "$output/ctest-$linkage.xml"
    cp "$build/CMakeCache.txt" "$output/CMakeCache-$linkage.txt"
    if [[ "$linkage" == shared ]]; then
        nm -D --defined-only "$build/libgpr_optim.so" > "$output/defined-symbols.txt"
        python - "$output/defined-symbols.txt" <<'PY'
from pathlib import Path
import sys
symbols = {line.split()[-1].split('@')[0] for line in Path(sys.argv[1]).read_text().splitlines() if line.strip()}
forbidden = {'exp', 'log', 'lgamma', 'signgam', 'cr_exp', 'cr_log', 'cr_lgamma',
             'gpr_core_exp', 'gpr_core_log', 'gpr_core_lgamma'}
leaked = symbols & forbidden
if leaked:
    raise RuntimeError(f'private GP math leaks process-wide symbols: {sorted(leaked)}')
print('private GP math symbol isolation: ok')
PY
    fi
done
