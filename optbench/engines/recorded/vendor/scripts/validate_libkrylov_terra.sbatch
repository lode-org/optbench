#!/usr/bin/env bash
#SBATCH --job-name=gpr-krylov-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin krylov "$@"
: "${GPR_OPENBLAS_PREFIX:?Set the matched OpenBLAS prefix}"
: "${GPR_RGMIN_SOURCE:?Set the supplied rgmin checkout}"
: "${GPR_LIBKRYLOV_BASELINE_BUILD:?Set the failing upstream build}"
export OPENBLAS_DIR="$GPR_OPENBLAS_PREFIX"
export LD_LIBRARY_PATH="$GPR_OPENBLAS_PREFIX/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PATH="$HOME/.cargo/bin:$PATH"
python - "$source_root" "$GPR_RGMIN_SOURCE" <<'PY'
import ctypes, hashlib, json, os, subprocess, sys
from pathlib import Path
source, rgmin = map(Path, sys.argv[1:])
library = ctypes.CDLL(str(Path(os.environ['GPR_OPENBLAS_PREFIX'], 'lib/libopenblas.so')))
library.openblas_get_config.restype = ctypes.c_char_p
record = {
    'openblas_config': library.openblas_get_config().decode(),
    'fortran_version': subprocess.check_output(['/usr/bin/f95', '--version'], text=True),
    'rgmin_revision': subprocess.check_output(['git', '-C', str(rgmin), 'rev-parse', 'HEAD'], text=True).strip(),
    'source_sha256': {str(p.relative_to(source)): hashlib.sha256(p.read_bytes()).hexdigest()
                      for p in sorted(source.rglob('*')) if p.is_file() and '.git' not in p.parts},
}
Path(os.environ['GPR_VALIDATION_OUTPUT'], 'inputs.json').write_text(json.dumps(record, indent=2)+'\n')
if 'USE64BITINT' in record['openblas_config']:
    raise RuntimeError('C_INT comparison requires LP64 OpenBLAS')
PY
baseline_status=0
ctest --test-dir "$GPR_LIBKRYLOV_BASELINE_BUILD" \
    -R '^(test_c_solve_real_equation|test_solve_real_equation)$' \
    --output-on-failure > "$output/baseline-tests.log" 2>&1 || baseline_status=$?
printf '%s\n' "$baseline_status" > "$output/baseline-status.txt"
build="$repro/software/libkrylov-lp64-build"
export LIBKRYLOV_DIR="$repro/software/libkrylov-lp64"
cmake -S "$source_root" -B "$build" -DCMAKE_BUILD_TYPE="${GPR_KRYLOV_BUILD_TYPE:-Release}" \
    -DCMAKE_C_COMPILER=/usr/bin/cc -DCMAKE_Fortran_COMPILER=/usr/bin/f95 \
    -DINTEGER_KIND=C_INT -DREAL_KIND=C_DOUBLE -DCOMPLEX_KIND=COMPLEX_C_DOUBLE \
    -DCHARACTER_KIND=C_CHAR -DLOGICAL_KIND=C_BOOL \
    -DBLAS_LIBRARIES="$GPR_OPENBLAS_PREFIX/lib/libopenblas.so" \
    -DLAPACK_LIBRARIES="$GPR_OPENBLAS_PREFIX/lib/libopenblas.so" \
    -DCMAKE_INSTALL_PREFIX="$LIBKRYLOV_DIR"
cmake --build "$build" --parallel "$SLURM_CPUS_PER_TASK"
test_status=0
ctest --test-dir "$build" --output-on-failure > "$output/lp64-tests.log" 2>&1 || test_status=$?
cp "$build/CMakeCache.txt" "$output/CMakeCache.txt"
if [ "$test_status" -ne 0 ]; then
    gdb --batch -ex 'break _gfortran_stop_numeric' -ex run -ex bt \
        -ex 'frame 1' -ex 'info locals' --args "$build/tests/test_dict" \
        > "$output/dictionary-backtrace.log" 2>&1
    gdb --batch -x "$repro/analysis/gdb/libkrylov_dictionary.gdb" \
        --args "$build/tests/test_dict" > "$output/dictionary-assignment.log" 2>&1
    exit "$test_status"
fi
cmake --install "$build"
export CARGO_TARGET_DIR="$repro/software/rgmin-krylov-lp64-target"
export CARGO_BUILD_JOBS="$SLURM_CPUS_PER_TASK"
cd "$GPR_RGMIN_SOURCE"
cargo test --locked --features libkrylov --lib libkrylov -- --nocapture \
    > "$output/rgmin-tests.log" 2>&1
