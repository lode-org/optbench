#!/usr/bin/env bash
#SBATCH --job-name=gpridge-device-search-build
#SBATCH --partition=48cpu_192mem
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=04:00:00
# Three complete GPRidge runtimes from one source revision for the matched
# searches of device_search.sbatch: Eigen, Kokkos on the host (Serial) and
# Kokkos on the device (Cuda). Each is built and packaged by the variant
# scripts of this repository, with the UMA oracle.
# Usage: sbatch --export=ALL,GPR_RELEASE_REVISION=<40 hex>,GPR_REPRO_REVISION=<40 hex> device_search_build.sbatch
set -euo pipefail
revision=${GPR_RELEASE_REVISION:?exact source revision}
repro_revision=${GPR_REPRO_REVISION:?exact reproduction revision}
[[ $revision =~ ^[0-9a-f]{40}$ && $repro_revision =~ ^[0-9a-f]{40}$ ]]
backends=${GPR_SEARCH_BACKENDS:-eigen kokkos-serial kokkos-cuda}
# Another host names its own tree: GPR_SEARCH_ROOT holds the gpridge clone
# and the campaign records, GPR_SEARCH_REPRO the reproduction checkout with
# its Snakemake environment, GPR_SEARCH_ENV the toolchain environment.
root=${GPR_SEARCH_ROOT:-$HOME/var/scratch/2026-11/gpridge-release-candidate}
base=${GPR_SEARCH_REPRO:-$HOME/wt/gpr_optim_repro}
prefix=${GPR_SEARCH_ENV:-$HOME/wt/gpr_optim-env2/.pixi/envs/scalapack}
work=/tmp/gpridge-device-search-build-$SLURM_JOB_ID
record=$root/campaigns/device-search-build-$SLURM_JOB_ID
workflow_python=$base/.pixi/envs/default/bin/python
short=${revision:0:9}
mkdir -m 700 "$work"
mkdir -p "$record/software" "$record/tests"
exec > >(tee "$record/runner.log") 2>&1
cp "$0" "$record/run.sbatch"
cleanup() {
 status=$?
 set +e
 printf 'DEVICE_SEARCH_BUILD_EXIT_CODE=%s\n' "$status" > "$record/exit-code"
 if test -d "$work/src/src-$short/build"; then
  tar -czf "$record/build-logs.tar.gz" -C "$work/src/src-$short/build" \
   $(cd "$work/src/src-$short/build" && ls -d command-logs */meson-logs 2>/dev/null)
 fi
 if test -f "$work/src/src-$short/.git"; then git -C "$root/gpridge" worktree remove --force "$work/src/src-$short"; fi
 if test -f "$work/repro/.git"; then git -C "$base" worktree remove --force "$work/repro"; fi
 python3 - "$work" "$record/cleanup.json" <<'PY'
from pathlib import Path
import json,os,shutil,sys
p=Path(sys.argv[1]);assert p.parent==Path('/tmp') and p.name=='gpridge-device-search-build-'+os.environ['SLURM_JOB_ID'] and not p.is_symlink()
count=0
if p.exists():
 assert p.stat().st_uid==os.getuid();count=1+sum(len(ds)+len(fs) for _,ds,fs in os.walk(p));shutil.rmtree(p)
Path(sys.argv[2]).write_text(json.dumps({'temporary_path':str(p),'entries_removed':count,'removed':not p.exists()},indent=2)+'\n')
PY
}
trap cleanup EXIT
export PATH="$(dirname "$workflow_python"):$prefix/bin:$HOME/.cargo/bin:$PATH"
export GPR_ENV_PREFIX=$prefix GPR_REPRO_ROOT=$work/repro
export CARGO_HOME=$work/cargo CARGO_NET_GIT_FETCH_WITH_CLI=true CARGO_BUILD_JOBS=16
export CUDA_VISIBLE_DEVICES=-1
mkdir "$work/tmp"
export TMPDIR=$work/tmp
unset PYTHONPATH GPR_ENGINE_LIBRARY GPRIDGE_BUILD_DIR GPR_BUILD_DIR
git -C "$root/gpridge" fetch origin "$revision"
git -C "$base" fetch https://github.com/HaoZeke/gpridge_repro.git "$repro_revision"
git -C "$base" worktree add --detach "$work/repro" "$repro_revision"
lscpu > "$record/cpu.txt"
df -i "$work" > "$record/inodes.txt"

# A Kokkos installation packed by an earlier job names the directory it was
# built in; point those names at the place it is unpacked to.
unpack_sdk() {
 local archive=$1 destination=$2 old
 mkdir "$destination"
 sha256sum "$archive" >> "$record/sdk-input-sha256.txt"
 tar -xzf "$archive" -C "$destination"
 for old in $(grep -rhoE '/tmp/gpridge-kokkos-[0-9]+' "$destination/install/lib64/cmake" | sort -u); do
  grep -rlF "$old" "$destination/install/lib64/cmake" | xargs sed -i \
   -e "s|$old/kokkos-5.2.2/bin/nvcc_wrapper|$destination/install/bin/nvcc_wrapper|g" \
   -e "s|$old/install|$destination/install|g"
 done
 ! grep -rqE '/tmp/gpridge-kokkos-[0-9]+' "$destination/install/lib64/cmake"
}

build_one() {
 local backend=$1 name=gp-$1-$short linalg=kokkos openmp=false
 local config=$record/$backend.yaml
 local -a binaries=()
 case $backend in
 eigen) linalg=eigen; openmp=true ;;
 # The distributed runtime of the publication protocol.
 scalapack) linalg=scalapack; openmp=true ;;
 kokkos-serial)
  unpack_sdk "${GPR_SEARCH_KOKKOS_SERIAL_SDK:-$root/campaigns/kokkos-serial-1926402/kokkos-sdk.tar.gz}" "$work/sdk-serial"
  export CMAKE_PREFIX_PATH="$work/sdk-serial/install${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
  export LD_LIBRARY_PATH="$work/sdk-serial/install/lib64:${LD_LIBRARY_PATH:-}" ;;
 kokkos-cuda)
  unpack_sdk "${GPR_SEARCH_KOKKOS_CUDA_SDK:-$root/campaigns/kokkos-cuda-1926910/kokkos-sdk.tar.gz}" "$work/sdk-cuda"
  local host_compiler cuda_prefix sysroot
  if [[ -n ${GPR_SEARCH_CUDA_PREFIX:-} ]]; then
   # Another host names its CUDA toolkit and the host compiler nvcc drives,
   # the ones its Kokkos device library was built with.
   cuda_prefix=$GPR_SEARCH_CUDA_PREFIX
   host_compiler=${GPR_SEARCH_CUDA_HOST_CXX:?host C++ compiler for nvcc}
   export PATH="$cuda_prefix/bin:$PATH"
   printf '%s\n%s\n' "$cuda_prefix" "$host_compiler" > "$record/modules-$backend.txt"
  else
   if [[ -z ${MODULEPATH:-} ]]; then
    export MODULEPATH=/opt/ohpc/pub/modulefiles:/opt/ohpc/pub/moduledeps/gnu12-openmpi4:/hpcapps/lib-edda/modules/all/Core:/hpcapps/lib-tools/modules/all
   fi
   set +u
   source /opt/ohpc/admin/lmod/lmod/init/bash
   module load GCCcore/12.3.0 binutils/2.40 CUDA/12.2.0
   set -u
   module -t list 2> "$record/modules-$backend.txt"
   host_compiler=$(command -v g++)
   cuda_prefix=$(dirname "$(dirname "$(command -v nvcc)")")
  fi
  sysroot=$("$prefix/bin/x86_64-conda-linux-gnu-c++" -print-sysroot)
  # No device on this node: the driver stub lets the programs load, and
  # device_search.sbatch runs them against the real driver.
  mkdir "$work/driver-runtime"
  ln -s "$cuda_prefix/lib64/stubs/libcuda.so" "$work/driver-runtime/libcuda.so.1"
  export NVCC_WRAPPER_DEFAULT_COMPILER=$host_compiler CUDA_ROOT=$cuda_prefix
  export CUDA_CACHE_PATH=$work/cuda-cache
  export CMAKE_PREFIX_PATH="$work/sdk-cuda/install${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
  export LD_LIBRARY_PATH="$work/driver-runtime:$work/sdk-cuda/install/lib64:$cuda_prefix/lib64:${LD_LIBRARY_PATH:-}"
  # nvcc compiles the device units over the host compiler the Kokkos device
  # library was built with. Every other unit, and every link, stays with
  # the compilers of the pinned prefix: its Fortran and runtime libraries
  # are newer than that host compiler's linker reads.
  binaries=("$host_compiler" "$cuda_prefix/bin/nvcc" "$sysroot") ;;
 *) echo "unknown backend $backend" >&2; return 2 ;;
 esac
 "$workflow_python" - "$config" "$name" "$revision" "$linalg" "$openmp" "$backend" "$prefix" "${binaries[@]}" <<'PY'
from pathlib import Path
import sys,yaml
config,name,revision,linalg,openmp,backend,prefix,*binaries=sys.argv[1:]
test='tests/test_eigenbackend' if backend=='eigen' else 'tests/test_kokkos_backend'
options={'use_anneal':'enabled'} if linalg=='scalapack' else {'linalg_backend':linalg,'use_mpi':'false','use_openmp':openmp,'use_anneal':'enabled'}
test=None if linalg=='scalapack' else test
build={'jobs':16,'meson_options':options,
       'targets':['gprn','gprd','libgpr_engine.so','subprojects/rgpot/CppCore/rgpot/UmaPot/libuma_engine.so']+([test] if test else [])}
if binaries:
 host,nvcc,sysroot=binaries
 build['native_binaries']={'cuda':[nvcc,'-ccbin',host,'-Xcompiler=--sysroot='+sysroot]}
Path(config).write_text(yaml.safe_dump({'variant':{'name':name,'revision':revision,'build':build,
 'package':{'require_flags':{'gprn':['--potential','--gp-hssvd'],'gprd':['--potential','--gp-hssvd']}}}},sort_keys=False))
PY
 "$workflow_python" "$work/repro/scripts/variant_build.py" --source "$record/$backend-source.json" --prefix "$prefix" --repro "$work/repro" --config "$config" --out "$record/$backend-build.json" > "$record/$backend-build.log"
 "$workflow_python" "$work/repro/scripts/variant_package.py" --build "$record/$backend-build.json" --repro "$work/repro" --prefix "$prefix" --software "$record/software" --config "$config" --out "$record/$backend-package.json"
 local build=$work/src/src-$short/build/$name
 mkdir -p "$record/tests/$backend"
 cp "$build"/tests/test_eigenbackend "$build"/tests/test_kokkos_backend "$record/tests/$backend/" 2>/dev/null || true
 if [ -n "$(ls "$record/tests/$backend")" ]; then
  sha256sum "$record/tests/$backend/"* > "$record/$backend-tests-sha256.txt"
 fi
 ldd "$build/gprn" > "$record/$backend-gprn-ldd.txt" || true
}

# GPR_SEARCH_REUSE_BUILD names an earlier record of the same revisions whose
# packaged runtimes stand for the backends this job does not build.
if [[ -n ${GPR_SEARCH_REUSE_BUILD:-} ]]; then
 [[ $GPR_SEARCH_REUSE_BUILD =~ ^[0-9]+$ ]]
 earlier=$root/campaigns/device-search-build-$GPR_SEARCH_REUSE_BUILD
 for backend in ${GPR_SEARCH_REUSE_BACKENDS:?backends to reuse}; do
  grep -q "\"revision\": \"$revision\"" "$earlier/$backend-package.json"
  cp "$earlier/$backend"-*.json "$earlier/$backend.yaml" "$earlier/$backend-tests-sha256.txt" "$record/"
  cp -r "$earlier/tests/$backend" "$record/tests/"
  grep -F "kokkos-${backend#kokkos-}-" "$earlier/sdk-input-sha256.txt" >> "$record/sdk-input-sha256.txt" || true
  printf 'REUSED %s from %s\n' "$backend" "$GPR_SEARCH_REUSE_BUILD"
 done
 all_backends="$GPR_SEARCH_REUSE_BACKENDS $backends"
else
 all_backends=$backends
fi
# Every variant is checked out before a change under test is applied: the
# source step refuses a modified tree. The record keeps the change.
for backend in $backends; do
 name=gp-$backend-$short
 "$workflow_python" "$work/repro/scripts/variant_source.py" --name "$name" --revision "$revision" --repo "$root/gpridge" --worktree-root "$work/src" --out "$record/$backend-source.json" > "$record/$backend-source.log"
done
if [[ -n ${GPR_SEARCH_PATCH:-} ]]; then
 cp "$GPR_SEARCH_PATCH" "$record/change.patch"
 git -C "$work/src/src-$short" apply "$record/change.patch"
 # A patch that moves a wrap pin leaves the subproject at the old revision,
 # which the build refuses. The checkout is in this job's own /tmp tree:
 # it is dropped and fetched again at the pin the patch names.
 for wrap in $(grep -oE '^\+\+\+ [a-z]/subprojects/[A-Za-z0-9_.-]+\.wrap' "$record/change.patch" | sed -E 's|.*/subprojects/(.*)\.wrap|\1|'); do
  case $work in /tmp/gpridge-device-search-build-$SLURM_JOB_ID) python3 -c 'import shutil,sys; shutil.rmtree(sys.argv[1], ignore_errors=True)' "$work/src/src-$short/subprojects/$wrap" ;; esac
  "$workflow_python" "$work/repro/scripts/source_wraps.py" "$work/src/src-$short" --wrap "$wrap"
  printf 'REFETCHED %s\n' "$wrap"
 done
fi
# The searches read the RPC schema of the rgpot revision that was compiled.
cp "$work/src/src-$short/subprojects/rgpot/CppCore/rgpot/rpc/Potentials.capnp" "$record/Potentials.capnp"
for backend in $backends; do
 # A subshell per backend: the modules and paths of one do not reach the next.
 ( build_one "$backend" )
 printf 'BUILT %s\n' "$backend"
done
"$workflow_python" - "$record" "$revision" "$repro_revision" $all_backends <<'PY'
from pathlib import Path
import json,sys
record=Path(sys.argv[1]);revision,repro,*backends=sys.argv[2:]
(record/'protocol.json').write_text(json.dumps({'source_revision':revision,'repro_revision':repro,'backends':backends,
 'kokkos':'5.2.2, Serial for the host runtime and Serial with Cuda (AMPERE80) for the device runtime',
 'build_allocation':'cpu','measurement_allocation':'separate GPU job'},indent=2)+'\n')
PY
printf '%s\n' MATCHED_EIGEN_AND_KOKKOS_RUNTIMES_BUILT
