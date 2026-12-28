#!/usr/bin/env bash
#SBATCH --job-name=gpr-exception-trace
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_validation.sh"
native_validation_begin debugger "$@"
cd "$source_root"
sha256sum "$1" > "$output/program.sha256"
if [ -n "${GPR_DEBUGGER_COMMANDS:-}" ]; then
    cp "$GPR_DEBUGGER_COMMANDS" "$output/commands.gdb"
    sha256sum "$output/commands.gdb" > "$output/commands.sha256"
    gdb --batch -x "$output/commands.gdb" --args "$@"
else
    gdb --batch -ex 'set pagination off' -ex 'catch throw' -ex run -ex 'bt 25' --args "$@"
fi
