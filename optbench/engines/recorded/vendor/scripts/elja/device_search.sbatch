#!/usr/bin/env bash
#SBATCH --job-name=gpridge-device-search
#SBATCH --partition=gpu-1xA100,gpu-2xA100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=64G
#SBATCH --time=08:00:00
# Complete saddle searches of paper reactions with the UMA oracle on the
# CPU and the GP posterior in three runtimes of one source revision: Eigen,
# Kokkos on the host and Kokkos on the device. Each search starts from the
# checked inputs, fits its own GP from the first observation, and is
# validated independently.
#
# Gates. The Kokkos numerical cases pass on the device before any search.
# Every Kokkos search must print its residency report, and the device
# runtime must report the Cuda execution space; a run that does not stops
# the job. The report (fits on the device, host fallbacks and their
# reasons, transfers) is kept with every row.
# Usage: sbatch --export=ALL,GPR_SEARCH_CASES="baker:01_hcn ...",GPR_SEARCH_REPS=3,GPR_SEARCH_BACKENDS="eigen kokkos-cuda" device_search.sbatch BUILD_JOB
set -euo pipefail
build_job=${1:?matched build job required}
[[ $build_job =~ ^[0-9]+$ ]] || exit 2
cases=${GPR_SEARCH_CASES:-baker:01_hcn baker:09_parentdielsalder birkholz:16_oxirane birkholz:11_grignard}
repetitions=${GPR_SEARCH_REPS:-3}
# Another host names its own tree: GPR_SEARCH_ROOT holds the gpridge clone
# and the campaign records, GPR_SEARCH_REPRO the reproduction checkout with
# its Snakemake environment, GPR_SEARCH_ENV the toolchain environment.
root=${GPR_SEARCH_ROOT:-$HOME/var/scratch/2026-11/gpridge-release-candidate}
build_record=$root/campaigns/device-search-build-$build_job
base=${GPR_SEARCH_REPRO:-$HOME/wt/gpr_optim_repro}
prefix=${GPR_SEARCH_ENV:-$HOME/wt/gpr_optim-env2/.pixi/envs/scalapack}
work=/tmp/gpridge-device-search-$SLURM_JOB_ID
record=$root/campaigns/device-search-$SLURM_JOB_ID
mkdir -m 700 "$work"
mkdir -p "$record"
exec > >(tee "$record/runner.log") 2>&1
cp "$0" "$record/run.sbatch"
cleanup() {
 status=$?
 set +e
 kill "${telemetry:-}" 2>/dev/null
 printf 'DEVICE_SEARCH_EXIT_CODE=%s\n' "$status" > "$record/exit-code"
 # The unpacked model cache of every search (hundreds of megabytes of
 # compiled model per cell) is not a result and is left out of the archive.
 if test -d "$work/results"; then tar -czf "$record/results.tar.gz" --exclude=.rgpot-cache -C "$work" results; fi
 if test -f "$work/source/.git"; then git -C "$root/gpridge" worktree remove --force "$work/source"; fi
 if test -f "$work/repro/.git"; then git -C "$base" worktree remove --force "$work/repro"; fi
 python3 - "$work" "$record/cleanup.json" <<'PY'
from pathlib import Path
import json,os,shutil,sys
p=Path(sys.argv[1]);assert p.parent==Path('/tmp') and p.name=='gpridge-device-search-'+os.environ['SLURM_JOB_ID'] and not p.is_symlink()
count=0
if p.exists():
 assert p.stat().st_uid==os.getuid();count=1+sum(len(ds)+len(fs) for _,ds,fs in os.walk(p));shutil.rmtree(p)
Path(sys.argv[2]).write_text(json.dumps({'temporary_path':str(p),'entries_removed':count,'removed':not p.exists()},indent=2)+'\n')
PY
}
trap cleanup EXIT
grep -q 'DEVICE_SEARCH_BUILD_EXIT_CODE=0' "$build_record/exit-code"
revision=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["source_revision"])' "$build_record/protocol.json")
repro_revision=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["repro_revision"])' "$build_record/protocol.json")
# The runner scripts come from the reproduction revision of the build unless
# GPR_SEARCH_REPRO_REVISION names a later one; the protocol records it.
repro_revision=${GPR_SEARCH_REPRO_REVISION:-$repro_revision}
# A job whose runtimes are all on the host needs no device and can run on a
# CPU partition (sbatch -p any_cpu --gres=none); it loads no CUDA module.
need_device=true
case " ${GPR_SEARCH_BACKENDS:-kokkos-cuda} " in *kokkos-cuda*) ;; *) need_device=false ;; esac
cuda_prefix=
if $need_device && [[ -n ${GPR_SEARCH_CUDA_PREFIX:-} ]]; then
 # Another host names its CUDA toolkit.
 cuda_prefix=$GPR_SEARCH_CUDA_PREFIX
 export PATH="$cuda_prefix/bin:$PATH"
 printf '%s\n' "$cuda_prefix" > "$record/modules.txt"
elif $need_device; then
 if [[ -z ${MODULEPATH:-} ]]; then
  export MODULEPATH=/opt/ohpc/pub/modulefiles:/opt/ohpc/pub/moduledeps/gnu12-openmpi4:/hpcapps/lib-edda/modules/all/Core:/hpcapps/lib-tools/modules/all
 fi
 set +u
 source /opt/ohpc/admin/lmod/lmod/init/bash
 module load GCCcore/12.3.0 CUDA/12.2.0
 set -u
 cuda_prefix=$(dirname "$(dirname "$(command -v nvcc)")")
 module -t list 2> "$record/modules.txt"
fi
if $need_device; then nvidia-smi -q > "$record/device.txt"; fi
lscpu > "$record/cpu.txt"
scontrol show job "$SLURM_JOB_ID" > "$record/slurm.txt"
git -C "$root/gpridge" fetch origin "$revision"
git -C "$root/gpridge" worktree add --detach "$work/source" "$revision"
git -C "$base" fetch https://github.com/HaoZeke/gpridge_repro.git "$repro_revision"
git -C "$base" worktree add --detach "$work/repro" "$repro_revision"
mkdir -p "$work/source/subprojects/rgpot/CppCore/rgpot/rpc" "$work/tmp"
# The run reads the RPC schema beside the bridge. The build record keeps the
# one of the rgpot revision it compiled; an older record without it falls
# back to a staged copy.
schema=$build_record/Potentials.capnp
if [ ! -f "$schema" ]; then schema=$root/gpu-inputs/Potentials.capnp; fi
cp "$schema" "$work/source/subprojects/rgpot/CppCore/rgpot/rpc/"
sha256sum "$schema" > "$record/schema-sha256.txt"
for dataset in baker uma birkholz environments; do ln -s "$root/publication-inputs-32874/$dataset" "$work/repro/data/$dataset"; done
for device in serial cuda; do
 # A build record holds the Kokkos installation of each runtime it built.
 grep -qF "kokkos-$device-" "$build_record/sdk-input-sha256.txt" || continue
 sdk=$(awk -v d="kokkos-$device-" 'index($2, d) { print $2 }' "$build_record/sdk-input-sha256.txt")
 (cd / && grep -F "kokkos-$device-" "$build_record/sdk-input-sha256.txt" | sha256sum -c -)
 mkdir "$work/sdk-$device"
 tar -xzf "$sdk" -C "$work/sdk-$device"
done
mkdir "$work/driver-runtime"
if $need_device; then
 driver_library=$(/sbin/ldconfig -p | awk '/libcuda[.]so[.]1 .*x86-64/ { print $NF; exit }')
 test -f "$driver_library"
 [[ $driver_library != */stubs/* ]]
 ln -s "$driver_library" "$work/driver-runtime/libcuda.so.1"
 printf '%s\n' "$driver_library" > "$record/driver-library.txt"
fi
export GPR_SOURCE_ROOT=$work/source GPR_ENV_PREFIX=$prefix GPR_REPRO_ROOT=$work/repro
export TMPDIR=$work/tmp PYTHONNOUSERSITE=1
source "$work/repro/scripts/native_environment.sh"
export CUDA_DEVICE_ORDER=PCI_BUS_ID
export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-}
export CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES%%,*}
export GPR_ALLOCATED_CUDA_DEVICES=$CUDA_VISIBLE_DEVICES
export CUDA_CACHE_PATH=$work/cuda-cache
export GPR_COMPARISON_BUILD_RECORD=$build_record
export GPR_DEVICE_LIBRARIES="$work/driver-runtime:$work/sdk-cuda/install/lib64:$cuda_prefix/lib64"
export GPR_HOST_LIBRARIES="$work/sdk-serial/install/lib64"
unset GPR_GPU_PREFIX GPR_TRAINING_PRODUCT_LIB GPR_KERNEL_FLOAT_LIB GPR_NATIVE_PROFILE GPR_SCHEME2_PROFILE GPR_SCHEME2_VERIFY
if $need_device; then
 nvidia-smi dmon -s um -d 1 -o T > "$record/dmon.txt" &
 telemetry=$!
fi
python3 - "$work" "$record" "$revision" "$repro_revision" "$repetitions" $cases <<'PY'
from pathlib import Path
import hashlib,json,os,random,re,subprocess,sys,tarfile
work,record=map(Path,sys.argv[1:3]); revision,repro_revision=sys.argv[3:5]
repetitions=int(sys.argv[5]); selected=[tuple(c.split(':')) for c in sys.argv[6:]]
build_record=Path(os.environ['GPR_COMPARISON_BUILD_RECORD']); repro=work/'repro'
backends=json.loads((build_record/'protocol.json').read_text())['backends']
# GPR_SEARCH_BACKENDS narrows the runtimes of this job. One host core of the
# Kokkos Serial runtime takes hours on a reaction with hundreds of pair
# types, so that comparison is run for the reactions where it finishes.
if os.environ.get('GPR_SEARCH_BACKENDS'):
 wanted=os.environ['GPR_SEARCH_BACKENDS'].split(); assert set(wanted)<=set(backends), wanted; backends=wanted
# GPR_SEARCH_ORACLE_PACKAGES names a directory of rebuild_uma_for_host.py
# outputs traced for cuda (<label>/<label>.pt2 and <label>/result.json). The
# cells that have one evaluate the oracle on the allocated device; the search
# itself stays on the runtime the backend names. GPR_SEARCH_ORACLE_LIBRARIES
# is the library path of the CUDA torch.
oracle_packages=os.environ.get('GPR_SEARCH_ORACLE_PACKAGES','')
oracle_libraries=os.environ.get('GPR_SEARCH_ORACLE_LIBRARIES','')
def environment(backend,runtime):
 env=os.environ.copy()
 extra={'kokkos-cuda':os.environ['GPR_DEVICE_LIBRARIES'],'kokkos-serial':os.environ['GPR_HOST_LIBRARIES']}.get(backend,'')
 # The device libraries come first: the runtime was packaged on a node
 # without a device and carries the driver stub it was linked against.
 env['LD_LIBRARY_PATH']=':'.join(x for x in (extra,str(runtime/'lib'),env['LD_LIBRARY_PATH']) if x)
 env['CUDA_VISIBLE_DEVICES']=os.environ['GPR_ALLOCATED_CUDA_DEVICES'] if backend=='kokkos-cuda' or oracle_packages else '-1'
 # An oracle on the device loads the CUDA build of the torch the engine was
 # compiled against; its libraries go ahead of the CPU build's.
 if oracle_packages and oracle_libraries: env['LD_LIBRARY_PATH']=oracle_libraries+':'+env['LD_LIBRARY_PATH']
 return env
runtimes={}; runtime_hashes={}
for backend in backends:
 package=json.loads((build_record/(backend+'-package.json')).read_text())
 assert package['revision']==revision
 archive=Path(package['archive'])
 with archive.open('rb') as f: digest=hashlib.file_digest(f,'sha256').hexdigest()
 assert digest==package['archive_sha256']
 destination=work/backend;destination.mkdir()
 with tarfile.open(archive) as t:
  roots={Path(m.name).parts[0] for m in t.getmembers()};assert len(roots)==1
  t.extractall(destination,filter='data')
 runtime=destination/roots.pop(); assert (runtime/'runtime.json').is_file()
 runtimes[backend]=runtime;runtime_hashes[backend]=digest
 # Gate: the linear-algebra cases of this runtime's backend pass here.
 for program in sorted((build_record/'tests'/backend).iterdir()):
  subprocess.run([str(program),'--gtest_output=xml:'+str(record/f'{backend}-{program.name}.xml')],env=environment(backend,runtime),cwd=work/'source',check=True)
panels=sorted({panel for panel,_ in selected})
source={panel:json.loads((repro/f'umaRuns/config/native_{panel}_verified_3ddd83b77.json').read_text()) for panel in panels}
# A label of * stands for every cell of the panel's own set.
selected=[(panel,cell['label']) for panel,label in selected for cell in source[panel]['cells'] if (label=='*' and cell.get('set',panel)==panel) or cell['label']==label]
oracle_device='cpu'
if oracle_packages:
 oracle_device='cuda'
 (repro/'data'/'uma_device').symlink_to(oracle_packages)
 wanted={label for _,label in selected}
 for panel in panels:
  for cell in source[panel]['cells']:
   if cell['label'] not in wanted: continue
   rebuilt=json.loads((Path(oracle_packages)/cell['label']/'result.json').read_text())
   assert rebuilt.get('exit_code')==0 and rebuilt.get('device')=='cuda', (cell['label'],rebuilt.get('exit_code'),rebuilt.get('device'))
   # The validation keeps the CPU package of the cell; the search takes the
   # device one. Both are named in the cell's input checksums.
   cell['validation_model']=cell['model']; cell['validation_sha256']=cell['sha256']
   cell['model']=f"uma_device/{cell['label']}/{cell['label']}.pt2"; cell['sha256']=rebuilt['package_sha256']
   sums=cell.get('input_sha256')
   if isinstance(sums,dict): sums[cell['model']]=rebuilt['package_sha256']
# GPR_SEARCH_RANKS and GPR_SEARCH_THREADS give the layout of every search;
# the publication protocol is four ranks with two threads each.
ranks=int(os.environ.get('GPR_SEARCH_RANKS','1')); threads=int(os.environ.get('GPR_SEARCH_THREADS','1'))
protocol={'source_revision':revision,'repro_revision':repro_revision,'build_record':str(build_record),'runtime_archives':runtime_hashes,
 'backends':backends,'mpi_ranks':ranks,'oracle_device':oracle_device,'host_threads':threads,'repetitions':repetitions,'cases':selected,
 'timings_include':'complete search process startup, oracle, GP covariance and factorization, solves, search and independent Hessian validation','runs':[]}
# GPR_SEARCH_STABLE_BASIS=true runs the searches with the stable-basis solve,
# the drivers' default, where a Kokkos runtime evaluates the fit objective on
# the device and builds the posterior on the host.
stable_basis=os.environ.get('GPR_SEARCH_STABLE_BASIS','false')=='true'
protocol['stable_basis']=stable_basis
# GPR_SEARCH_LINALG_MODE=reproducible fixes the order of every reduction, so
# the search does not follow the kernels a CPU model selects; unset, the
# drivers keep their default (library).
linalg_mode=os.environ.get('GPR_SEARCH_LINALG_MODE','')
mode_args=['--linalg-mode',linalg_mode] if linalg_mode else []
protocol['linalg_mode']=linalg_mode or 'default'
# GPR_SEARCH_BAND_ARGS and GPR_SEARCH_DIMER_ARGS append options to the two
# drivers (space separated), for a matched run of one option.
band_more=os.environ.get('GPR_SEARCH_BAND_ARGS','').split()
dimer_more=os.environ.get('GPR_SEARCH_DIMER_ARGS','').split()
protocol['band_args']=band_more;protocol['dimer_args']=dimer_more
configs={}
for backend in runtimes:
 for panel in source:
  c=json.loads(json.dumps(source[panel]));c.update(linalg_threads=threads,kernel_threads=1,band_hssvd=stable_basis,dimer_hssvd=stable_basis,ci_index_certificate=False,sidpp_geodesic=True,band_extra_args=['--irc-certificate','false']+mode_args+band_more,dimer_extra_args=list(mode_args)+dimer_more,oracle_device=oracle_device)
  path=record/f'{panel}-{backend}.json';path.write_text(json.dumps(c,indent=2)+'\n');configs[panel,backend]=path
runs=[(rep,panel,label,backend) for rep in range(1,repetitions+1) for panel,label in selected for backend in runtimes]
random.Random(42).shuffle(runs)
report=re.compile(r'Device posterior: execution (\w+), device fits (\d+) .*?host fallbacks (\d+)')
for rep,panel,label,backend in runs:
 c=json.loads(configs[panel,backend].read_text()); index=next(i for i,x in enumerate(c['cells']) if x['label']==label)
 out=work/'results'/f'{backend}-r{rep}';runtime=runtimes[backend]
 # The runner files a case under the set its manifest cell names.
 case=out/c['cells'][index].get('set',panel)/label
 env=environment(backend,runtime); env['RGSADDLE_LIBRARY']=str(runtime/'lib/librgsaddle.so');env['GPR_BUILD_DIR']=str(runtime)
 command=[str(repro/'h2h/optbench_launch.sh'),'native-case',str(case/'optbench-native.json'),sys.executable,'--','--manifest',str(configs[panel,backend]),'--index',str(index),'--data',str(repro/'data'),'--build',str(runtime),'--params',str(repro/'umaRuns/params/paper_c555918f7.toml'),'--output',str(out),'--timeout','14400','--mpi-ranks',str(ranks)]
 print('RUN',backend,rep,panel,label,flush=True);subprocess.run(command,env=env,check=True)
 result=json.loads((case/'result.json').read_text());v=result['validation']
 residency=[]
 for log in sorted(case.rglob('*.log')):
  lines=[line.strip() for line in log.read_text(errors='replace').splitlines() if 'Device posterior' in line or 'fallback' in line.lower() or line.startswith('GP phase times')]
  if lines: residency.append({'log':str(log.relative_to(out)),'lines':lines})
 reports=[m for entry in residency for line in entry['lines'] for m in [report.search(line)] if m]
 if backend.startswith('kokkos'):
  # Gate: a Kokkos runtime reports where its posterior lived, in the
  # execution space its name says.
  assert reports, 'no residency report from '+backend
  spaces={m.group(1) for m in reports}
  assert (spaces=={'Cuda'}) if backend=='kokkos-cuda' else ('Cuda' not in spaces), (backend,spaces)
 row={'backend':backend,'repetition':rep,'panel':panel,'label':label,'passed':bool(result['passed']),'status':result['status'],
  'certified':v.get('certified'),'max_force_eV_per_A':v.get('max_force_eV_per_A'),'force_tolerance':result['settings']['force_tolerance'],
  'search_calls':result['search_calls'],'validation_calls':result['validation_calls'],'search_wall_s':result['search_wall_s'],'pipeline_wall_s':result['pipeline_wall_s'],
  'device_fits':sum(int(m.group(2)) for m in reports),'host_fallbacks':sum(int(m.group(3)) for m in reports),'residency':residency}
 protocol['runs'].append(row);(record/'protocol.json').write_text(json.dumps(protocol,indent=2)+'\n')
 print('DONE',json.dumps({k:row[k] for k in row if k!='residency'}),flush=True)
 for entry in residency:
  for line in entry['lines']:
   if 'Device posterior' in line or 'fallback' in line.lower(): print('  ',entry['log'],line[:400],flush=True)
assert len(protocol['runs'])==len(runs)
failed=[(r['backend'],r['label'],r['repetition']) for r in protocol['runs'] if not r['passed']]
print('SEARCHES',len(runs),'NOT ACCEPTED',failed)
PY
kill "${telemetry:-}" 2>/dev/null || true
printf '%s\n' MATCHED_EIGEN_KOKKOS_SEARCH_CAMPAIGN_DONE
