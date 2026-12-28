#!/usr/bin/env bash
#SBATCH --job-name=rgmin-sphere
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=3
#SBATCH --mem=24G
#SBATCH --time=00:20:00
set -euo pipefail
: "${GPR_REPRO_ROOT:?}"
: "${GPR_ENV_PREFIX:?}"
: "${RGMIN_REVISION:?}"
: "${RGMIN_ARCHIVE_SHA256:?}"
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
archive="$GPR_REPRO_ROOT/software/rgmin-$RGMIN_REVISION.tar.gz"
root="${GPR_SOURCE_ROOT:-${GPR_REPRO_ROOT%_repro}}/build/rgmin-sphere"
input="$root/$RGMIN_REVISION"
out="$GPR_REPRO_ROOT/results/rgmin-sphere/$RGMIN_REVISION-$SLURM_JOB_ID"
mkdir -p "$input" "$out"
printf '%s  %s\n' "$RGMIN_ARCHIVE_SHA256" "$archive" | sha256sum --check
if [[ ! -e "$input/Cargo.toml" ]]; then tar -xf "$archive" -C "$input"; fi
cd "$input"
printf '%s\n' "$RGMIN_REVISION" > "$out/revision.txt"
printf '%s\n' "$RGMIN_ARCHIVE_SHA256" > "$out/source-sha256.txt"
targets=(--test sphere_lbfgs)
if [[ ${RGMIN_FULL_SUITE:-0} == 1 ]]; then
    targets+=(--lib --test session --test c_abi)
fi
cargo test --release --locked --features capi --target-dir "$root/target" \
    "${targets[@]}" -- --nocapture > "$out/sphere_lbfgs.log" 2>&1 || code=$?
printf '%s\n' "${code:-0}" > "$out/status.txt"
exit "${code:-0}"
