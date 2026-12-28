#!/usr/bin/env bash
#SBATCH --job-name=gpridge-strong
#SBATCH --account=rohitg
#SBATCH --partition=rome
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=128
#SBATCH --cpus-per-task=1
#SBATCH --exclusive
#SBATCH --time=06:00:00
#SBATCH --output=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling/logs/%x-%j.log
# Strong scaling of the distributed GP factorization, solves, log-determinant
# and trace at a fixed covariance order. One allocation holds every layout, and
# successive repetitions walk the layouts in opposite orders so that drift on
# the node does not line up with the rank count.
# Usage: sbatch [--nodes=K] scale_strong.sbatch MODULE N "RANKS..." [REPS] [NB] [TRACE] [MODES]
set -euo pipefail
module purge
module_name=${1:?module}
size=${2:?covariance order}
ranks_list=${3:?rank counts}
repetitions=${4:-3}
block=${5:-64}
trace_cols=${6:-2048}
modes=${7:-reproducible,library}
root=/scratch-shared/rohitg/2026-11-gpridge-submission/scaling
prefix=$HOME/.local/share/gpridge/native-easybuild/software
record=$root/records/strong-$SLURM_JOB_ID
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
trap 'status=$?; printf "STRONG_EXIT_CODE=%s\n" "$status"; printf "%s\n" "$status" > "$record/exit-code"' EXIT
set +u
module load 2026
export PATH="$HOME/.local/bin:$PATH"
export EB_LOCAL_CONFIG="${EB_LOCAL_CONFIG:-$HOME/.local/bin/config.toml}"
eval "$(eb-local env --project "$prefix")"
module load "$module_name"
set -u
eb-local --version > "$record/eb-local.txt"
module -t list 2> "$record/modules.txt"
bench=$EBROOTGPRIDGE/libexec/gpridge/bench_distributed_gp
test -x "$bench"
export LD_LIBRARY_PATH=$EBROOTGPRIDGE/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1
export OMP_PROC_BIND=true OMP_PLACES=cores
sha256sum "$bench" "$EBROOTGPRIDGE/lib/libgpridge.so" > "$record/binary-sha256.txt"
ldd "$bench" > "$record/ldd.txt"
srun --nodes="$SLURM_JOB_NUM_NODES" --ntasks-per-node=1 --ntasks="$SLURM_JOB_NUM_NODES" \
    bash -c 'hostname; lscpu' > "$record/cpu.txt"
printf 'module=%s n=%s nb=%s rhs=16 trace_cols=%s modes=%s repetitions=%s ranks=%s nodes=%s\n' \
    "$module_name" "$size" "$block" "$trace_cols" "$modes" "$repetitions" "$ranks_list" \
    "$SLURM_JOB_NUM_NODES" | tee "$record/plan.txt"
per_node=$SLURM_NTASKS_PER_NODE
for repetition in $(seq 1 "$repetitions"); do
    order=$ranks_list
    if [ $((repetition % 2)) -eq 0 ]; then
        order=$(printf '%s\n' $ranks_list | tac | paste -sd' ')
    fi
    for ranks in $order; do
        nodes=$(( (ranks + per_node - 1) / per_node ))
        label=strong-n$size-nodes$nodes-r$ranks-rep$repetition
        begin=$(date +%s.%N)
        srun --mpi=pmix --mem=0 --nodes="$nodes" --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores \
            --distribution=block:block "$bench" --n "$size" --nb "$block" --threads 1 \
            --rhs 16 --trace-cols "$trace_cols" --reps 3 --linalg-mode "$modes" \
            --label "$label" --json "$record/$label.jsonl" > "$record/$label.out" 2>&1
        end=$(date +%s.%N)
        # Gate: one MPI job of the requested size wrote the rows. Ranks that
        # start without a process manager each run alone and report one rank.
        python3 -c 'import json,sys; rows=[json.loads(l) for l in open(sys.argv[1])]; want=(int(sys.argv[2]),int(sys.argv[3])); modes=sys.argv[4].split(","); bad=[(r["nprocs"],r["nodes"]) for r in rows if (r["nprocs"],r["nodes"])!=want]; assert not bad and [r["mode"] for r in rows]==modes, ("launch differs from the request", want, bad[:3], [r["mode"] for r in rows][:6])' \
            "$record/$label.jsonl" "$ranks" "$nodes" "$modes"
        printf '%s wall_seconds=%s\n' "$label" "$(echo "$end - $begin" | bc)" | tee -a "$record/legs.txt"
    done
done
sacct -j "$SLURM_JOB_ID" --format=JobID,Elapsed,AllocTRES%60 --parsable2 > "$record/sacct.txt" || true
printf '%s\n' STRONG_SCALING_DONE
