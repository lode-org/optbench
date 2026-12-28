#!/usr/bin/env python3
"""Compare affine covariance assembly from two frozen source archives."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import tarfile


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('before', 'after', 'prefix', 'runtime', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    repro = Path(__file__).resolve().parents[1]
    benchmark = repro / 'analysis/benchmark_chart_kernel.cpp'
    records = {}
    for arm in ('before', 'after'):
        archive = getattr(args, arm).resolve()
        source = output / arm
        with tarfile.open(archive) as stream:
            provenance = json.load(stream.extractfile('source-provenance.json'))
            members = [m for m in stream.getmembers() if m.name in {
                'gpr/covariance_functions/ManifoldEnergyForceKernel.cpp',
                'gpr/covariance_functions/ManifoldEnergyForceKernel.h',
                'gpr/auxiliary/InternalCoordinates.h'}]
            if len(members) != 3:
                raise ValueError('source archive lacks the kernel dependencies')
            stream.extractall(source, members=members, filter='data')
        binary = source / 'benchmark'
        command = [str(args.prefix / 'bin/x86_64-conda-linux-gnu-c++'),
                   '-std=c++20', '-O3', '-DNDEBUG', '-march=x86-64-v3',
                   '-ffp-contract=off', '-DEIGEN_USE_BLAS',
                   '-DEIGEN_USE_LAPACKE', '-I' + str(source),
                   '-I' + str(args.prefix / 'include/eigen3'),
                   '-I' + str(args.prefix / 'include'), str(benchmark),
                   str(source / 'gpr/covariance_functions/ManifoldEnergyForceKernel.cpp'),
                   '-L' + str(args.runtime / 'lib'), '-lgpr_optim',
                   '-Wl,-rpath,' + str(args.runtime / 'lib'),
                   '-Wl,-rpath-link,' + str(args.runtime / 'lib'),
                   '-L' + str(args.prefix / 'lib'), '-lopenblas',
                   '-pthread', '-o', str(binary)]
        with (source / 'build.log').open('w') as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        matrices = source / 'matrices.bin'
        run = subprocess.run([str(binary), str(matrices)], capture_output=True,
                             text=True, check=False)
        (source / 'measurements.jsonl').write_text(run.stdout)
        (source / 'run.stderr').write_text(run.stderr)
        run.check_returncode()
        values = [json.loads(line) for line in run.stdout.splitlines()]
        records[arm] = {'revision': provenance['source_revision'],
                        'archive_sha256': digest(archive),
                        'binary_sha256': digest(binary),
                        'matrices_sha256': digest(matrices),
                        'seconds': [v['seconds'] for v in values],
                        'command': command}
    same = records['before']['matrices_sha256'] == records['after']['matrices_sha256']
    report = {'arms': records, 'identical_matrices': same,
              'median_speedup': statistics.median(records['before']['seconds']) /
                                statistics.median(records['after']['seconds']),
              'benchmark_sha256': digest(benchmark),
              'runtime_sha256': digest(args.runtime / 'runtime.json'),
              'slurm_job_id': os.environ.get('SLURM_JOB_ID')}
    (output / 'result.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'identical_matrices': same,
                      'median_speedup': report['median_speedup']}), flush=True)
    if not same:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
