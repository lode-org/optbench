#!/usr/bin/env bash
#SBATCH --job-name=gpr-optbench
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=04:00:00
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
profile=$(realpath "${1:?Pass a committed OptBench TOML profile}")
workflow_runner="$repro/.pixi/envs/default/bin/snakemake"
mapfile -t runtime_paths < <("$repro/.pixi/envs/default/bin/python" - "$profile" <<'PYPROFILE'
import os, sys, tomllib
from pathlib import Path
settings = tomllib.loads(Path(sys.argv[1]).read_text())
for value in (settings["runtime"]["environment"], settings["paths"]["results"],
              settings["runtime"].get("gprn", settings["runtime"].get("gprd"))):
    print(Path(os.path.expandvars(os.path.expanduser(value))).resolve())
PYPROFILE
)
export GPR_ENV_PREFIX=${runtime_paths[0]}
source "$repro/scripts/native_environment.sh"
binary_dir=$(dirname "${runtime_paths[2]}")
if [[ -d "$binary_dir/lib" ]]; then
    export LD_LIBRARY_PATH="$binary_dir/lib:$LD_LIBRARY_PATH"
fi
if [[ -f "$binary_dir/lib/librgsaddle.so" ]]; then
    export RGSADDLE_LIBRARY="$binary_dir/lib/librgsaddle.so"
fi
mkdir -p "${runtime_paths[1]}"
cd "${runtime_paths[1]}"
exec "$workflow_runner" --snakefile "$repro/optbench/workflow/Snakefile" \
    --config "profile=$profile" --cores "${SLURM_CPUS_PER_TASK:-1}" \
    --resources "mem_mb=${SLURM_MEM_PER_NODE:-6000}" \
    --keep-going --printshellcmds --latency-wait 30
