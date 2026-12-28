#!/usr/bin/env bash
# Compile an archive snapshot through the configured source path.
set -euo pipefail
: "${GPR_REPRO_ROOT:?}"
: "${GPR_SOURCE_ROOT:?}"
: "${GPR_SOURCE_ARCHIVE:?}"
: "${GPR_SOURCE_REVISION:?}"
: "${GPR_FROZEN_SOURCE_PARENT:?}"
: "${SLURM_JOB_ID:?}"
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
source "$GPR_REPRO_ROOT/scripts/native_source_lock.sh"
source_root=$(realpath "$GPR_SOURCE_ROOT")
build=${GPR_BUILD_DIR:-build-native}
if [[ "$build" != /* ]]; then build="$source_root/$build"; fi
build=$(realpath "$build")
frozen="$GPR_FROZEN_SOURCE_PARENT/$GPR_SOURCE_REVISION-$SLURM_JOB_ID"
mkdir -p "$GPR_FROZEN_SOURCE_PARENT"
mkdir "$frozen"
# Generated dependency inputs accompany the archived project sources.
copy_source=${GPR_FROZEN_SOURCE_BASE:-$source_root}
rsync -a --exclude='/build*' --exclude='target' --exclude='cargo-target' \
    --exclude='.git' --exclude='.pixi' --exclude='*.log' \
    --exclude='/.native-build.lock' "$copy_source/" "$frozen/"
python "$GPR_REPRO_ROOT/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$frozen"
python "$GPR_REPRO_ROOT/scripts/stage_native_source.py" "$GPR_SOURCE_ARCHIVE" "$frozen" --verify
# The parent holds the shared build lock while the child sees its private
# source snapshot at the paths recorded in the existing Meson configuration.
bwrap --die-with-parent --bind / / --dev-bind /dev /dev \
    --bind "$frozen" "$source_root" \
    --bind "$build" "$build" --chdir "$source_root" \
    --setenv GPR_FROZEN_SOURCE_ACTIVE 1 "$@"
