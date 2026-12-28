#!/usr/bin/env bash
#SBATCH --job-name=gpr-freeze
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source "$repro/scripts/native_environment.sh"
source "$repro/scripts/native_source_lock.sh"
build=${GPR_BUILD_DIR:-build-native}
if [[ "$build" != /* ]]; then
    build="${GPR_SOURCE_ROOT:?}/$build"
fi
if [[ -n ${GPR_SOURCE_ARCHIVE:-} ]]; then
    printf '%s  %s\n' "${GPR_SOURCE_SHA256:?}" "$GPR_SOURCE_ARCHIVE" | sha256sum --check
    source_arguments=(--build-state "$build/.gpr-native-source.json")
    if [[ -n ${GPR_PREVIOUS_SOURCE_ARCHIVE:-} ]]; then
        printf '%s  %s\n' "${GPR_PREVIOUS_SOURCE_SHA256:?}" "$GPR_PREVIOUS_SOURCE_ARCHIVE" | sha256sum --check
        source_arguments+=(--previous-archive "$GPR_PREVIOUS_SOURCE_ARCHIVE")
    fi
    bash "$repro/scripts/stage_native_source.sh" "$GPR_SOURCE_ARCHIVE" "${GPR_SOURCE_ROOT:?}" "${source_arguments[@]}"
    python "$repro/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$GPR_SOURCE_ROOT" --verify
fi
python - "$repro/scripts" "${GPR_SOURCE_ROOT:?}" "${GPR_SOURCE_REVISION:?}" "${GPR_SOURCE_ARCHIVE:-}" <<'PYREV'
import json, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from package_native_runtime import checkout_commit
source, expected, archive = Path(sys.argv[2]), sys.argv[3], sys.argv[4]
if archive:
    revision = checkout_commit(source, Path(archive))
else:
    revision = json.loads((source / 'source-provenance.json').read_text())['source_revision']
if revision != expected:
    raise ValueError('packaging revision differs from staged source')
PYREV

if [[ -n ${GPR_USE_OPENBLAS:-} ]]; then
    case "$GPR_USE_OPENBLAS" in
        true|false) ;;
        *) printf 'GPR_USE_OPENBLAS must be true or false\n' >&2; exit 2 ;;
    esac
    meson configure "$build" -Duse_openblas="$GPR_USE_OPENBLAS"
fi
potserv_targets=()
potserv_arguments=()
case "${GPR_INCLUDE_POTSERV:-false}" in
    true)
        potserv_targets+=(subprojects/rgpot/CppCore/potserv)
        potserv_arguments+=(--include-potserv)
        ;;
    false) ;;
    *) printf 'GPR_INCLUDE_POTSERV must be true or false\n' >&2; exit 2 ;;
esac
transport_arguments=()
case "${GPR_INCLUDE_GPU_TRANSPORTS:-false}" in
    true) transport_arguments+=(--include-gpu-transports) ;;
    false) ;;
    *) printf 'GPR_INCLUDE_GPU_TRANSPORTS must be true or false\n' >&2; exit 2 ;;
esac
test_targets=("$@")
if (( $# == 0 )); then
    test_targets=(tests/test_cusolver_eigh tests/test_stable_basis
                  tests/test_stable_basis_nd tests/test_gpr tests/test_scg)
fi
ninja -C "$build" -j "${GPR_BUILD_JOBS:-${SLURM_CPUS_PER_TASK:-1}}" \
    gprn gprd subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so \
    "${potserv_targets[@]}" "${test_targets[@]}"
if [[ -n ${GPR_SOURCE_ARCHIVE:-} ]]; then
    python "$repro/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$GPR_SOURCE_ROOT" \
        --build-state "$build/.gpr-native-source.json" --record-built
fi
device_arguments=()
if [[ -n ${GPR_ENVIRONMENT_GPU_LIBRARY:-} ]]; then
    device_arguments+=(--environment-gpu-library "$GPR_ENVIRONMENT_GPU_LIBRARY")
fi
if [[ -n ${GPR_KERNEL_FLOAT_LIB:-} ]]; then
    device_arguments+=(--predict-product-library "$GPR_KERNEL_FLOAT_LIB")
fi
if [[ -n ${GPR_TRAINING_PRODUCT_LIB:-} ]]; then
    device_arguments+=(--training-product-library "$GPR_TRAINING_PRODUCT_LIB")
fi
exec python "$repro/scripts/package_native_runtime.py" \
    --build "$build" \
    --saddle-library "${RGSADDLE_LIBRARY:?}" \
    --destination "${GPR_RUNTIME_DIR:?}" \
    --source-revision "${GPR_SOURCE_REVISION:?}" \
    --glibc-max "${GPR_GLIBC_MAX:-2.28}" "${device_arguments[@]}" "${potserv_arguments[@]}" "${transport_arguments[@]}" \
    --test-executables "${test_targets[@]}"
