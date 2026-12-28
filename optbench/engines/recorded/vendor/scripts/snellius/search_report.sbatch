#!/usr/bin/env bash
#SBATCH --job-name=gpridge-search-report
#SBATCH --account=rohitg
#SBATCH --partition=genoa
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=24
#SBATCH --time=00:30:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# One complete band search with one installed module, keeping the closing
# report of the driver: oracle calls, convergence, phase times and the
# device-residency line of a Kokkos build.
# Usage: sbatch search_report.sbatch MODULE REACTANT PRODUCT [extra gprn options...]
set -euo pipefail
module purge
module_name=${1:?module}
reactant=$(readlink -e "${2:?reactant}")
product=$(readlink -e "${3:?product}")
shift 3
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
prefix=$HOME/.local/share/gpridge/native-easybuild/software
record=$root/records/search-report-$SLURM_JOB_ID
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
trap 'status=$?; printf "SEARCH_REPORT_EXIT_CODE=%s\n" "$status"; printf "%s\n" "$status" > "$record/exit-code"' EXIT
set +u
module load 2026
export PATH=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/tools/eb-local-3.3.0:$PATH
eval "$(eb-local env --project "$prefix")"
module load "$module_name"
set -u
module -t list 2> "$record/modules.txt"
lscpu > "$record/cpu.txt"
if command -v nvidia-smi >/dev/null 2>&1; then
    nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > "$record/device.txt" || true
    nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader -l 1 > "$record/gpu-memory.csv" &
    sampler=$!
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cp "$reactant" "$record/reactant.con"
cp "$product" "$record/product.con"
cd "$record"
begin=$(date +%s.%N)
status=0
srun --exact --ntasks=1 --cpus-per-task="$SLURM_CPUS_PER_TASK" --cpu-bind=cores \
    gprn --reactant reactant.con --product product.con --potential lj --nimages 7 \
    --gp-model-profile gprd_zbl --output neb.h5 --write-con band.con "$@" > gprn.log 2>&1 || status=$?
end=$(date +%s.%N)
if [ -n "${sampler:-}" ]; then kill "$sampler" 2>/dev/null || true; fi
printf 'exit=%s wall_seconds=%s\n' "$status" "$(echo "$end - $begin" | bc)"
grep -E '^(Oracle calls:|Barrier energy|Converged:|Certified:|Outer relaxation iterations|GP phase times|GP fit partition|GP work sizes|Device posterior:)' gprn.log || true
if [ -s gpu-memory.csv ]; then
    printf 'device process peak MiB: %s\n' "$(cut -d, -f2 gpu-memory.csv | tr -dc '0-9\n' | sort -n | tail -1)"
fi
test "$status" -eq 0
