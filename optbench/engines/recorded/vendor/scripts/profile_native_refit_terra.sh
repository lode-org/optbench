#!/usr/bin/env bash
set -euo pipefail
repro=${GPR_REPRO_ROOT:?}
pid=${1:?Pass the native GP process id}
case_name=${2:?Pass the molecular case name}
binary=$(readlink -f "/proc/$pid/exe")
case "$binary" in "$repro"/software/*/gprn|"$repro"/software/*/gprd) ;; *) exit 2;; esac
output="$repro/results/refit-profile-$case_name-$pid"
mkdir -p "$output"
readlink -f "/proc/$pid/cwd" > "$output/working-directory.txt"
tr '\0' '\n' < "/proc/$pid/cmdline" > "$output/command.txt"
sha256sum "$binary" "$(dirname "$binary")/lib/libgpr_optim.so" > "$output/programs.sha256"
perf record -F 99 -g --call-graph dwarf -p "$pid" -o "$output/perf.data" -- sleep 30
perf report --stdio -i "$output/perf.data" --percent-limit 1 > "$output/report.txt"
