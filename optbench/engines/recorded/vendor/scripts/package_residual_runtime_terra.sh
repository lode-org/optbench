#!/usr/bin/env bash
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
source "$repro/scripts/native_environment.sh"
source "$repro/scripts/native_source_lock.sh"
: "${GPR_SOURCE_REVISION:?}" "${GPR_SOURCE_ARCHIVE:?}" "${GPR_SOURCE_SHA256:?}"
revision=${GPR_SOURCE_REVISION:0:9}
printf '%s  %s\n' "$GPR_SOURCE_SHA256" "$GPR_SOURCE_ARCHIVE" | sha256sum --check
bash "$repro/scripts/stage_native_source.sh" "$GPR_SOURCE_ARCHIVE" "$GPR_SOURCE_ROOT"
python - <<'PYCHECK'
import json, os
from pathlib import Path
actual=json.loads(Path(os.environ['GPR_SOURCE_ROOT'], 'source-provenance.json').read_text())
if actual['source_revision'] != os.environ['GPR_SOURCE_REVISION']:
    raise RuntimeError('native source revision differs from packaging request')
PYCHECK
export GPR_RUNTIME_DIR="$repro/software/runtime-$revision/build-native"
bash "$repro/scripts/package_native_terra.sbatch" \
    tests/test_gpr tests/test_atomic_dimer tests/test_gpneb tests/test_kernel_operator \
    tests/test_featomic_environment tests/test_mpi_communicator tests/test_local_executor \
    tests/test_environment_gpu_executor tests/test_environment_kernel_work tests/test_pair_cutoff \
    tests/test_dimer test_gprd_cli test_gprn_cli
archive="$repro/software/runtime-$revision.tar.gz"
tar -C "$repro/software/runtime-$revision" -czf "$archive" build-native
checksum=$(sha256sum "$archive")
checksum=${checksum%% *}
python "$repro/scripts/install_native_runtime.py" \
    --destination "$repro/software/native-$revision" \
    --source-revision "$GPR_SOURCE_REVISION" \
    --source-archive "$GPR_SOURCE_ARCHIVE" --source-sha256 "$GPR_SOURCE_SHA256" \
    --runtime-archive "$archive" --runtime-sha256 "$checksum"
sha256sum "$archive" "$GPR_RUNTIME_DIR/runtime.json"
