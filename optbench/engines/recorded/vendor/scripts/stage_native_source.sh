#!/usr/bin/env bash
# Stage changed source files directly for an incremental native build.
set -euo pipefail
archive=${1:?Pass the source archive}
source_root=${2:?Pass the source checkout}
script_directory=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
shift 2
python "$script_directory/stage_native_source.py" "$archive" "$source_root" "$@"
sha256sum "$archive"
