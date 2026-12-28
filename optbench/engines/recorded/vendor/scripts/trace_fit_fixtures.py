"""Compile a diagnostic fixture replay against a pinned native runtime."""
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess

repro = Path(os.environ['GPR_REPRO_ROOT'])
source = Path(os.environ['GPR_FIXTURE_ROOT'])
runtime = Path(os.environ['GPR_RUNTIME_DIR'])
output = Path(os.environ['GPR_TRACE_OUTPUT'])
build = Path(os.environ['GPR_COMPILE_DATABASE']).parent
output.mkdir(parents=True, exist_ok=True)
manifest = json.loads((runtime / 'runtime.json').read_text())
provenance = json.loads((source / 'source-provenance.json').read_text())
if manifest['source_revision'] != provenance['source_revision']:
    raise ValueError('fixture source and runtime revisions differ')
scg = (source / 'tests/gpr/ml/SCGTest.cpp').read_text()
gp = (source / 'tests/gpr/ml/GaussianProcessRegressionTest.cpp').read_text()
fixtures = scg[scg.index('struct ScgFixtureData {'):scg.index('struct BarrierCurvatureProbe {')]
fixtures += gp[gp.index('gpr::AtomsConfiguration makePairLocalConfiguration()'):gp.index('}  // namespace\n\nTEST_F(GaussianProcessRegressionTest,\n       PairLocalTiles')]
(output / 'fit-fixtures.inc').write_text(fixtures)
entries = json.loads(Path(os.environ['GPR_COMPILE_DATABASE']).read_text())
entry = next(e for e in entries if e['file'].endswith('gpr/ml/gp/StableBasis.cpp'))
args = entry.get('arguments') or shlex.split(entry['command'])
flags = []
for arg in args:
    if arg.startswith('-I'):
        p = (build / arg[2:]).resolve()
        if p.is_relative_to(build.parent) and not p.is_relative_to(build):
            p = source / p.relative_to(build.parent)
        flags.append('-I' + str(p))
    elif arg.startswith('-D') or arg in ['-std=c++20', '-ffp-contract=off', '-march=x86-64-v3', '-pthread']:
        flags.append(arg)
compiler = args[0]
binary = output / 'trace-fit-fixtures'
command = [compiler, *flags, '-O2', '-I' + str(output), str(repro / 'analysis/trace_fit_fixtures.cpp'),
           '-L' + str(runtime / 'lib'), '-lgpr_optim', '-L' + str(Path(os.environ['CONDA_PREFIX']) / 'lib'),
           '-lmpi', '-Wl,--allow-shlib-undefined', '-Wl,-rpath,' + str(runtime / 'lib'), '-o', str(binary)]
record = {'compile': command, 'runtime': manifest, 'fixture_source': provenance,
          'source_sha256': {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in
              [repro / 'analysis/trace_fit_fixtures.cpp', output / 'fit-fixtures.inc']}}
(output / 'inputs.json').write_text(json.dumps(record, indent=2) + '\n')
subprocess.run(command, check=True)
for mode in ['scg', 'uncertain', 'warm']:
    run = output / mode
    run.mkdir()
    (run / 'tests').mkdir()
    shutil.copytree(source / 'tests/reference', run / 'tests/reference')
    with (run / 'trace.log').open('w') as log:
        subprocess.run([str(binary), mode], cwd=run, stdout=log, stderr=subprocess.STDOUT, check=True)
