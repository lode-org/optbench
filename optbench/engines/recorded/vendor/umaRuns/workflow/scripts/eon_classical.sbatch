#!/bin/bash
# One eOn cell inside the paper allocation: 4 tasks, 2 CPU slots, exclusive.
# The batch script runs once. eOn does not start four MPI ranks.
# validate_native_saddle runs in this process, so the interpreter is the
# campaign python named by EON_PYTHON. An isolated script environment
# does not carry that stack.
#SBATCH --job-name=eon-matched
#SBATCH --partition=short
#SBATCH --time=00:30:00
#SBATCH --mem=12000
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=2
#SBATCH --exclusive
#SBATCH --hint=nomultithread
#SBATCH --output=%x-%A_%a.out
set -euo pipefail
UMA=/users/home/rog32/wt/gpr_optim/uma-ua/.pixi/envs/scalapack
export LD_LIBRARY_PATH="${UMA}/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PATH="${UMA}/bin:${PATH}"
if [[ -n "${EON_PYEXTRA:-}" ]]; then
  export PYTHONPATH="${EON_PYEXTRA}${PYTHONPATH:+:$PYTHONPATH}"
fi
cd "$EON_ROOT"
exec "${EON_REPRO:-$EON_ROOT}/h2h/optbench_launch.sh" classical-baselines "$EON_ROOT/optbench-eon-$SLURM_ARRAY_TASK_ID.json" "$EON_PYTHON" -- \
  --config "$EON_CONFIG" --tasks "$EON_TASKS" --root "$EON_ROOT" \
  --index "$SLURM_ARRAY_TASK_ID"
