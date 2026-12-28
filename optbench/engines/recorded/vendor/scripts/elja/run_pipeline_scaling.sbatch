#!/usr/bin/env bash
#SBATCH --job-name=gpridge-pipeline
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=48G
#SBATCH --time=02:00:00
# Molecular posterior pipeline (conditioning, hyperparameter gradient,
# prediction with variance) over a grid of atoms and geometries, from the
# programs a compile-only resident job staged. A resident-cuda stage runs on
# the allocated device; a resident-serial stage runs on one host core.
# Each case is its own process and appends one JSON row; the grid stops at
# the first case that fails, and the rows before it are kept.
# Usage: sbatch [-p PARTITION --gres=gpu:1] run_pipeline_scaling.sbatch STAGE [REPS] ["ATOMS GEOMS;..."]
set -euo pipefail
stage=${1:?staged resident campaign}
[[ $stage =~ ^resident-(cuda|serial)-[0-9]+$ ]]
kind=${BASH_REMATCH[1]}
repetitions=${2:-3}
grid=${3:-"8 16;16 32;16 80;16 128;32 64;32 128;64 64;64 128;128 64"}
root=$HOME/var/scratch/2026-11/gpridge-release-candidate
input=$root/campaigns/$stage
record=$root/campaigns/pipeline-scaling-$kind-$SLURM_JOB_ID
work=/tmp/gpridge-pipeline-$SLURM_JOB_ID
prefix=$HOME/wt/gpr_optim-env2/.pixi/envs/scalapack
mkdir -m 700 "$work"
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
cleanup() {
 status=$?
 kill "${telemetry:-}" 2>/dev/null || true
 printf '%s\n' "$status" > "$record/exit-code"
 python3 - "$work" "$record/cleanup.json" <<'PY'
from pathlib import Path
import json,os,shutil,sys
p=Path(sys.argv[1]);assert p.parent==Path('/tmp') and p.name=='gpridge-pipeline-'+os.environ['SLURM_JOB_ID'] and not p.is_symlink()
assert p.stat().st_uid==os.getuid()
count=1+sum(len(ds)+len(fs) for _,ds,fs in os.walk(p));shutil.rmtree(p)
Path(sys.argv[2]).write_text(json.dumps({'entries_removed':count,'removed':not p.exists()})+'\n')
PY
}
trap cleanup EXIT
trap 'exit 143' TERM INT
cp "$0" "$record/run.sbatch"
cp "$input/source-revision.txt" "$input/source-tree.txt" "$record/"
(cd "$input" && sha256sum -c device-programs.sha256) > "$record/verified-programs.txt"
tar -xzf "$input/device-programs.tar.gz" -C "$work"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 GPR_LINALG_THREADS=1
lscpu > "$record/cpu.txt"
if [[ $kind == cuda ]]; then
 sdk=$root/campaigns/kokkos-cuda-1926910/kokkos-sdk.tar.gz
 if [[ -z ${MODULEPATH:-} ]]; then
  export MODULEPATH=/opt/ohpc/pub/modulefiles:/opt/ohpc/pub/moduledeps/gnu12-openmpi4:/hpcapps/lib-edda/modules/all/Core:/hpcapps/lib-tools/modules/all
 fi
 set +u
 source /opt/ohpc/admin/lmod/lmod/init/bash
 set -u
 module load GCCcore/12.3.0 binutils/2.40 CUDA/12.2.0
 module -t list 2> "$record/modules.txt"
 cuda_prefix=$(dirname "$(dirname "$(command -v nvcc)")")
 driver_library=$(/sbin/ldconfig -p | awk '/libcuda[.]so[.]1 .*x86-64/ { print $NF; exit }')
 test -f "$driver_library"
 [[ $driver_library != */stubs/* ]]
 mkdir "$work/driver-runtime"
 ln -s "$driver_library" "$work/driver-runtime/libcuda.so.1"
 ln -s "$driver_library" "$work/driver-runtime/libcuda.so"
 tar -xzf "$sdk" -C "$work"
 export LD_LIBRARY_PATH="$work/driver-runtime:$work/install/lib64:$work/install/lib:$prefix/lib:$cuda_prefix/lib64:${LD_LIBRARY_PATH:-}"
 nvidia-smi -q > "$record/device.txt"
 nvidia-smi dmon -s um -d 1 -o T > "$record/dmon.txt" &
 telemetry=$!
 expected=Cuda
else
 sdk=$root/campaigns/kokkos-serial-1926402/kokkos-sdk.tar.gz
 export CUDA_VISIBLE_DEVICES=-1
 tar -xzf "$sdk" -C "$work"
 export LD_LIBRARY_PATH="$work/install/lib64:$work/install/lib:$prefix/lib:${LD_LIBRARY_PATH:-}"
 expected=Serial
fi
sha256sum "$sdk" > "$record/sdk-input-sha256.txt"
bench=$work/check/build/bench_molecular_posterior
# Gate: the staged program runs in the execution space its stage names.
"$bench" 3 8 > "$record/gate.json"
grep -q "\"execution\":\"$expected\"" "$record/gate.json"
IFS=';' read -r -a cases <<< "$grid"
for repetition in $(seq 1 "$repetitions"); do
 for case in "${cases[@]}"; do
  read -r atoms geometries <<< "$case"
  begin=$(date +%s.%N)
  if ! "$bench" "$atoms" "$geometries" > "$work/row.json" 2> "$work/row.err"; then
   printf 'FAILED atoms=%s geometries=%s repetition=%s\n' "$atoms" "$geometries" "$repetition"
   cat "$work/row.err" | tail -5
   cp "$work/row.err" "$record/failed-a$atoms-g$geometries-rep$repetition.err"
   exit 1
  fi
  end=$(date +%s.%N)
  python3 - "$work/row.json" "$repetition" "$(echo "$end - $begin" | bc)" >> "$record/molecular-scaling.jsonl" <<'PY'
import json,sys
row=json.load(open(sys.argv[1]));row['repetition']=int(sys.argv[2]);row['process_seconds']=float(sys.argv[3])
print(json.dumps(row))
PY
  tail -1 "$record/molecular-scaling.jsonl" | cut -c1-200
 done
done
if [[ $kind == cuda ]]; then
 for order in 512 2048 4096 8192; do
  "$work/check/build/bench_dense_backend" "$order" 64 7 > "$record/dense-$order-64.csv" 2> "$record/dense-$order-64.stderr"
 done
fi
printf '%s\n' PIPELINE_SCALING_PASSED
