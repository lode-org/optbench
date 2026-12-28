#!/usr/bin/env bash
#SBATCH --job-name=gpridge-gpu-probe
#SBATCH --account=rohitg
#SBATCH --partition=gpu_a100
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=18
#SBATCH --gpus-per-node=1
#SBATCH --time=00:10:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# Device, driver, CPU and EESSI target of one GPU node type. The driver
# version bounds the CUDA toolkit a device build can use there.
set -euo pipefail
module purge
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
record=$root/records/gpu-probe-$SLURM_JOB_ID
mkdir -p "$record"
printf '%s\n' "$SLURM_JOB_PARTITION" > "$record/partition.txt"
hostname > "$record/host.txt"
nvidia-smi --query-gpu=name,driver_version,memory.total,compute_cap --format=csv > "$record/device.txt"
nvidia-smi > "$record/nvidia-smi.txt"
lscpu > "$record/cpu.txt"
set +u
module load 2026
export PATH=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/tools/eb-local-3.3.0:$PATH  # eb-local 3.3.0, release binary with the site file of the 3.1.0 module
set -u
printf '%s\n' "${EESSI_SOFTWARE_SUBDIR:-unset}" > "$record/eessi-target.txt"
eval "$(eb-local env --project "$HOME/.local/share/gpridge/native-easybuild/software")"
module -t avail 2>&1 | grep -i -E '^(CUDA|Kokkos|magma|GPRidge|foss)/' > "$record/modules.txt" || true
ls -d /scratch-node/* > "$record/scratch-node.txt" 2>&1 || true
cat "$record"/device.txt "$record"/eessi-target.txt "$record"/modules.txt
printf '%s\n' GPU_PROBE_DONE
