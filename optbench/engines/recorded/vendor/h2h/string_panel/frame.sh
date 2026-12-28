#!/bin/bash
# Framed log. The header is the command output itself.
set -u
log=$1
shift
if [[ -e "$log" ]]; then
  printf 'refusing to open an existing frame log: %s\n' "$log" >&2
  exit 1
fi
repo=$(cd "$(dirname "$0")/../.." && pwd)
{
  date -u
  uname -m
  hostname
  uname -n
  echo "frame.sh:${LINENO}: OMP_NUM_THREADS=${OMP_NUM_THREADS-}"
  echo "frame.sh:${LINENO}: gpridge_runtime_source=$(python3 -c 'import json; print(json.load(open("/src/runtime/build-native/runtime.json"))["files"]["gprn"]["source"])')"
  echo "frame.sh:${LINENO}: gpridge_source_revision=$(python3 -c 'import json; print(json.load(open("/src/runtime/build-native/runtime.json"))["source_revision"])')"
  echo "frame.sh:${LINENO}: MKL_NUM_THREADS=${MKL_NUM_THREADS-}"
  echo "frame.sh:${LINENO}: OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS-}"
  env -u OMP_NUM_THREADS -u MKL_NUM_THREADS -u OPENBLAS_NUM_THREADS nproc
  grep -m1 "model name" /proc/cpuinfo
  git -C "$repo" remote get-url origin
  git -C "$repo" rev-parse HEAD
  git -C "$repo" status
  pwd
  printf '%s\n' "${TMPDIR-}"
  sha256sum "$POTENTIAL_PATH" "$ENGINE_PATH"
  printf '%q ' "$@"
  printf '\n'
} >"$log"
set +e
"$@" >>"$log" 2>&1
code=$?
{
  date -u
  printf 'exit_code=%s\n' "$code"
} >>"$log"
exit "$code"
