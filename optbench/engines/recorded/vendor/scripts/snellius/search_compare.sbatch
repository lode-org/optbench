#!/usr/bin/env bash
#SBATCH --job-name=gpridge-search
#SBATCH --account=rohitg
#SBATCH --partition=gpu_a100
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=18
#SBATCH --gpus-per-node=1
#SBATCH --time=01:00:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# One complete GP band search with the device and host Kokkos installations.
# The legs alternate in one allocation. The search is accepted only if both
# installations converge, certify, and report the same oracle calls; their
# barriers are compared afterwards. Wall time is recorded beside those lines,
# and the device process is sampled for GPU memory while it runs.
# Usage: sbatch search_compare.sbatch DEVICE_MODULE HOST_MODULE REACTANT PRODUCT [REPS] [IMAGES]
set -euo pipefail
module purge
device_module=${1:?device module}
host_module=${2:?host module}
reactant=$(readlink -e "${3:?reactant}")
product=$(readlink -e "${4:?product}")
repetitions=${5:-3}
images=${6:-7}
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
prefix=$HOME/.local/share/gpridge/native-easybuild/software
record=$root/records/search-$SLURM_JOB_ID
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
trap 'status=$?; printf "SEARCH_EXIT_CODE=%s\n" "$status"; printf "%s\n" "$status" > "$record/exit-code"' EXIT
set +u
module load 2026
export PATH=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/tools/eb-local-3.3.0:$PATH  # eb-local 3.3.0, release binary with the site file of the 3.1.0 module
eval "$(eb-local env --project "$prefix")"
set -u
printf '%s\n' "$SLURM_JOB_PARTITION" > "$record/partition.txt"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > "$record/device.txt"
lscpu > "$record/cpu.txt"
sha256sum "$reactant" "$product" > "$record/input-sha256.txt"
cores=$SLURM_CPUS_PER_TASK

run_leg() {
    local kind=$1 label=$2 module_name
    if [ "$kind" = device ]; then module_name=$device_module; else module_name=$host_module; fi
    (
        set +u
        module load "$module_name"
        set -u
        module -t list 2> "$record/modules-$kind.txt"
        export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
        work=$record/$label
        mkdir "$work"
        cp "$reactant" "$work/reactant.con"
        cp "$product" "$work/product.con"
        cd "$work"
        gprn --version > version.txt 2>&1 || true
        sampler=
        if [ "$kind" = device ]; then
            nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader -l 1 > gpu-memory.csv &
            sampler=$!
        else
            export CUDA_VISIBLE_DEVICES=
        fi
        begin=$(date +%s.%N)
        status=0
        srun --exact --ntasks=1 --cpus-per-task="$cores" --cpu-bind=cores \
            gprn --reactant reactant.con --product product.con \
            --potential lj --nimages "$images" --gp-model-profile gprd_zbl \
            --output neb.h5 --write-con band.con ${GPRN_EXTRA:-} > gprn.log 2>&1 || status=$?
        end=$(date +%s.%N)
        if [ -n "$sampler" ]; then kill "$sampler" 2>/dev/null || true; fi
        grep -E '^(Oracle calls:|Barrier energy|Converged:|Certified:|Outer relaxation iterations|Device posterior:)' gprn.log > summary.txt || true
        printf '%s kind=%s exit=%s wall_seconds=%s\n' "$label" "$kind" "$status" \
            "$(echo "$end - $begin" | bc)" >> "$record/legs.txt"
        test "$status" -eq 0
    )
}

for repetition in $(seq 1 "$repetitions"); do
    if [ $((repetition % 2)) -eq 1 ]; then
        run_leg device "device-rep$repetition"
        run_leg host "host-rep$repetition"
    else
        run_leg host "host-rep$repetition"
        run_leg device "device-rep$repetition"
    fi
done
python3 - "$record" <<'PY'
import re, sys
from pathlib import Path
record = Path(sys.argv[1])
calls, barriers = {}, {}
for leg in sorted(p for p in record.iterdir() if (p / "summary.txt").is_file()):
    text = (leg / "summary.txt").read_text()
    assert "Converged: yes" in text and "Certified: yes" in text, leg.name
    calls[leg.name] = re.search(r"^Oracle calls: (\d+)", text, re.M).group(1)
    barriers[leg.name] = float(re.search(r"^Barrier energy \(eV\): (\S+)", text, re.M).group(1))
    memory = leg / "gpu-memory.csv"
    if memory.is_file():
        peak = max((int(line.split(",")[1].split()[0]) for line in memory.read_text().splitlines() if "MiB" in line), default=0)
        print(f"{leg.name}: device process peak {peak} MiB")
print("oracle calls", calls)
print("barriers", barriers)
assert len(set(calls.values())) == 1, "oracle calls differ between legs"
spread = max(barriers.values()) - min(barriers.values())
print(f"barrier spread {spread:.3e} eV")
assert spread < 1e-3
PY
printf '%s\n' SEARCH_COMPARISON_PASSED
