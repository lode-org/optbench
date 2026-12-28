#!/usr/bin/env bash
#SBATCH --job-name=gpr-native-validation
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=02:00:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin gpr "$@"
export GPR_INDEX_ESCAPE_AUDIT="$output/index-escape-audit.txt"
export GPR_TRAINING_AUDIT="$output/training-audit.txt"
cd "$source_root"
build=${GPR_BUILD_DIR:-build-native}
if [[ ${GPR_REFRESH_DEPENDENCIES:-false} == true ]]; then
    meson setup --reconfigure --clearcache "$build"
fi
# Optimized validation omits full debug information unless requested.
case "${GPR_BUILD_DEBUG:-false}" in
    true|false) meson configure "$build" "-Ddebug=${GPR_BUILD_DEBUG:-false}" ;;
    *) printf 'GPR_BUILD_DEBUG must be true or false\n' >&2; exit 2 ;;
esac
if [[ -n "${GPR_LINALG_BACKEND:-}" ]]; then
    case "$GPR_LINALG_BACKEND" in
        scalapack|slate) meson configure "$build" "-Dlinalg_backend=$GPR_LINALG_BACKEND" ;;
        *) printf 'Native distributed validation requires scalapack or slate\n' >&2; exit 2 ;;
    esac
fi
if [[ -n "${GPR_USE_OPENBLAS:-}" ]]; then
    case "$GPR_USE_OPENBLAS" in
        true|false) meson configure "$build" "-Duse_openblas=$GPR_USE_OPENBLAS" ;;
        *) printf 'GPR_USE_OPENBLAS must be true or false\n' >&2; exit 2 ;;
    esac
fi
for artifact in testlog.json testlog.txt; do
    if [ -f "$build/meson-logs/$artifact" ]; then
        cp "$build/meson-logs/$artifact" "$output/input-$artifact"
    fi
done
runtime_targets=(gprn gprd subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so)
programs=("$build/gprn" "$build/gprd")
case "${GPR_INCLUDE_POTSERV:-false}" in
    true)
        runtime_targets+=(subprojects/rgpot/CppCore/potserv)
        programs+=("$build/subprojects/rgpot/CppCore/potserv")
        ;;
    false) ;;
    *) printf 'GPR_INCLUDE_POTSERV must be true or false\n' >&2; exit 2 ;;
esac
ninja -C "$build" -j "${GPR_BUILD_JOBS:-${SLURM_CPUS_PER_TASK:-1}}" build.ninja
meson test -C "$build" --no-rebuild --list "$@" > "$output/selected-tests.txt"
ninja -C "$build" -j "${GPR_BUILD_JOBS:-${SLURM_CPUS_PER_TASK:-1}}" "${runtime_targets[@]}"
for program in "${programs[@]}"; do
    dependencies=$(ldd "$program")
    if [[ "$dependencies" == *'not found'* ]]; then
        printf '%s\n' "$dependencies" >&2
        exit 1
    fi
done
export NINJA="$repro/scripts/native_ninja.sh"
status=0
touch "$output/test-command-start"
meson test -C "$build" --verbose --print-errorlogs --num-processes 2 "$@" || status=$?
for artifact in testlog.json testlog.txt; do
    if [ "$build/meson-logs/$artifact" -nt "$output/test-command-start" ]; then
        cp "$build/meson-logs/$artifact" "$output/$artifact"
    fi
done
cp "$build/meson-info/intro-buildoptions.json" "$output/build-options.json"
sha256sum "${programs[@]}" > "$output/programs.sha256"
if [[ "$status" == 0 && -n "${GPR_SOURCE_ARCHIVE:-}" ]]; then
    python "$repro/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$source_root" \
        --build-state "$build/.gpr-native-source.json" --record-built
fi
exit "$status"
