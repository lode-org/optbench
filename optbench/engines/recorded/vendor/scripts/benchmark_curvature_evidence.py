#!/usr/bin/env python3
"""Measure full and reduced joint curvature likelihoods from a frozen header."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess
import tarfile


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('archive', 'prefix', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    repro = Path(__file__).resolve().parents[1]
    benchmark = repro / 'analysis/benchmark_curvature_evidence.cpp'
    header = 'gpr/optimization/SmoothedCurvatureSpectrum.h'
    with tarfile.open(args.archive) as archive:
        members = [m for m in archive.getmembers()
                   if m.isfile() and m.name.startswith(('gpr/', 'backend/'))
                   and m.name.endswith(('.h', '.hpp'))]
        archive.extractall(out, members=members, filter='data')
    binary = out / 'benchmark'
    command = [str(args.prefix / 'bin/x86_64-conda-linux-gnu-c++'),
               '-std=c++20', '-O3', '-DNDEBUG', '-march=x86-64-v3',
               '-ffp-contract=off', '-DEIGEN_USE_BLAS', '-DEIGEN_USE_LAPACKE',
               '-I' + str(out), '-I' + str(args.prefix / 'include/eigen3'),
               '-I' + str(args.prefix / 'include'), str(benchmark),
               '-L' + str(args.prefix / 'lib'), '-lopenblas', '-pthread',
               '-Wl,-rpath,' + str(args.prefix / 'lib'), '-o', str(binary)]
    with (out / 'build.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    result = subprocess.run([str(binary)], capture_output=True, text=True)
    (out / 'measurements.jsonl').write_text(result.stdout)
    (out / 'run.stderr').write_text(result.stderr)
    result.check_returncode()
    rows = [json.loads(line) for line in result.stdout.splitlines()]
    report = {'measurements': rows,
              'median_speedup': statistics.median(r['full_seconds'] for r in rows) /
                                statistics.median(r['reduced_seconds'] for r in rows),
              'archive_sha256': digest(args.archive), 'header_sha256': digest(out/header),
              'benchmark_sha256': digest(benchmark), 'binary_sha256': digest(binary),
              'slurm_job_id': os.environ.get('SLURM_JOB_ID'), 'command': command}
    (out / 'result.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'median_speedup': report['median_speedup'],
                      'scaled_difference': max(r['scaled_difference'] for r in rows)}))


if __name__ == '__main__':
    main()
