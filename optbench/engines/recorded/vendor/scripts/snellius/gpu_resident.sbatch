#!/usr/bin/env bash
#SBATCH --job-name=gpridge-resident
#SBATCH --account=rohitg
#SBATCH --partition=gpu_a100
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=18
#SBATCH --gpus-per-node=1
#SBATCH --time=01:30:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# Complete molecular posterior pipeline (conditioning, hyperparameter
# gradient, prediction with variance) on one device against the host Kokkos
# build on the cores of the same allocation.
#
# The device and host legs alternate inside one allocation, so a difference
# between the two is not a difference between nodes. A gate runs first: the
# device binary must report the Cuda execution space and the host binary must
# not, and a device leg must hold memory on the GPU while it runs. A leg that
# fails a gate stops the job before any timing is recorded.
# Usage: sbatch gpu_resident.sbatch DEVICE_MODULE HOST_MODULE [REPS] ["ATOMS:GEOMETRIES ..."]
set -euo pipefail
module purge
device_module=${1:?device module}
host_module=${2:?host module}
repetitions=${3:-3}
cases=${4:-"8:16 8:64 16:32 16:128 32:32 32:128 64:32 64:128 128:64"}
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
prefix=$HOME/.local/share/gpridge/native-easybuild/software
record=$root/records/resident-$SLURM_JOB_ID
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
trap 'status=$?; kill "${telemetry:-}" 2>/dev/null || true; printf "RESIDENT_EXIT_CODE=%s\n" "$status"; printf "%s\n" "$status" > "$record/exit-code"' EXIT
set +u
module load 2026
export PATH="$HOME/.local/bin:$PATH"
export EB_LOCAL_CONFIG="${EB_LOCAL_CONFIG:-$HOME/.local/bin/config.toml}"
eval "$(eb-local env --project "$prefix")"
set -u
eb-local --version > "$record/eb-local.txt"
printf '%s\n' "$SLURM_JOB_PARTITION" > "$record/partition.txt"
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv > "$record/device.txt"
lscpu > "$record/cpu.txt"
cores=$SLURM_CPUS_PER_TASK

# run_leg KIND THREADS ATOMS GEOMETRIES LABEL: one process, one JSON row.
run_leg() {
    local kind=$1 threads=$2 atoms=$3 geometries=$4 label=$5 module_name
    if [ "$kind" = device ]; then module_name=$device_module; else module_name=$host_module; fi
    (
        set +u
        module load "$module_name"
        set -u
        module -t list 2> "$record/modules-$kind.txt"
        bench=$EBROOTGPRIDGE/libexec/gpridge/bench_molecular_posterior
        export LD_LIBRARY_PATH=$EBROOTGPRIDGE/lib:${LD_LIBRARY_PATH:-}
        export OMP_NUM_THREADS=$threads OMP_PROC_BIND=spread OMP_PLACES=cores
        export OPENBLAS_NUM_THREADS=$threads FLEXIBLAS_NUM_THREADS=$threads MKL_NUM_THREADS=$threads
        sha256sum "$bench" > "$record/binary-$kind.sha256"
        if [ "$kind" = host ]; then export CUDA_VISIBLE_DEVICES=; fi
        begin=$(date +%s.%N)
        srun --exact --ntasks=1 --cpus-per-task="$cores" --cpu-bind=cores \
            "$bench" "$atoms" "$geometries" > "$record/$label.json" 2> "$record/$label.err"
        end=$(date +%s.%N)
        printf '%s kind=%s threads=%s process_seconds=%s\n' "$label" "$kind" "$threads" \
            "$(echo "$end - $begin" | bc)" >> "$record/legs.txt"
    )
}

# Gate 1: each binary runs in the execution space its module names.
run_leg device 1 8 16 gate-device
run_leg host "$cores" 8 16 gate-host
grep -q '"execution":"Cuda"' "$record/gate-device.json"
if grep -q '"execution":"Cuda"' "$record/gate-host.json"; then
    echo "GATE FAILED: the host module runs on the device"; exit 1
fi
grep -o '"execution":"[A-Za-z]*"' "$record/gate-device.json" "$record/gate-host.json"

# Gate 2: a device leg holds its factor and descriptors in GPU memory.
nvidia-smi --query-compute-apps=pid,used_memory --format=csv,noheader -l 1 \
    > "$record/gate-device-memory.csv" &
sampler=$!
run_leg device 1 64 128 gate-memory
kill "$sampler" 2>/dev/null || true
order=$(( 128 * (3 * 64 + 1) ))
python3 - "$record/gate-device-memory.csv" "$order" <<'PY'
import sys
rows = [line.split(",") for line in open(sys.argv[1]) if "MiB" in line]
peak = max((int(row[1].split()[0]) for row in rows), default=0)
order = int(sys.argv[2])
factor = order * order * 8 / 2**20
print(f"device peak {peak} MiB; one dense factor of order {order} is {factor:.0f} MiB")
assert peak >= factor, "GATE FAILED: the factor is not resident on the device"
PY

# Device utilization and memory over the measured legs, one sample per second.
nvidia-smi dmon -s um -d 1 -o T > "$record/dmon.txt" &
telemetry=$!
for repetition in $(seq 1 "$repetitions"); do
    for case in $cases; do
        atoms=${case%%:*}; geometries=${case##*:}
        tag=a$atoms-g$geometries-rep$repetition
        if [ $((repetition % 2)) -eq 1 ]; then
            run_leg device 1 "$atoms" "$geometries" "device-$tag"
            run_leg host "$cores" "$atoms" "$geometries" "host$cores-$tag"
            run_leg host 1 "$atoms" "$geometries" "host1-$tag"
        else
            run_leg host 1 "$atoms" "$geometries" "host1-$tag"
            run_leg host "$cores" "$atoms" "$geometries" "host$cores-$tag"
            run_leg device 1 "$atoms" "$geometries" "device-$tag"
        fi
    done
done
kill "$telemetry" 2>/dev/null || true
sacct -j "$SLURM_JOB_ID" --format=JobID,Elapsed,AllocTRES%60 --parsable2 > "$record/sacct.txt" || true
printf '%s\n' RESIDENT_PIPELINE_DONE
