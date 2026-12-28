#!/usr/bin/env python3
"""Measure complete curvature smoothing with a frozen MPI runtime."""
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
    for name in ('archive', 'prefix', 'runtime', 'output'):
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    repro = Path(__file__).resolve().parents[1]
    benchmark = repro / 'analysis/benchmark_curvature_spectrum_mpi.cpp'
    with tarfile.open(args.archive) as archive:
        source = json.load(archive.extractfile('source-provenance.json'))
        members = [m for m in archive.getmembers()
                   if m.isfile() and m.name.startswith(('gpr/', 'backend/'))
                   and m.name.endswith(('.h', '.hpp'))]
        archive.extractall(out, members=members, filter='data')
    runtime = json.loads((args.runtime / 'runtime.json').read_text())
    if runtime['source_revision'] != source['source_revision']:
        raise ValueError('benchmark source and runtime revisions differ')
    for name, record in runtime['files'].items():
        if digest(args.runtime / name) != record['sha256']:
            raise ValueError('runtime checksum differs: ' + name)
    binary = out / 'benchmark'
    command = [str(args.prefix / 'bin/mpicxx'), '-std=c++20', '-O3', '-DNDEBUG',
               '-march=x86-64-v3', '-ffp-contract=off', '-DEIGEN_USE_BLAS',
               '-DEIGEN_USE_LAPACKE', '-DGPR_HAVE_MPI', '-DGPR_LINALG_SCALAPACK',
               '-I' + str(out), '-I' + str(args.prefix / 'include/eigen3'),
               '-I' + str(args.prefix / 'include'), str(benchmark),
               '-L' + str(args.runtime / 'lib'), '-lgpr_optim',
               '-L' + str(args.prefix / 'lib'), '-lopenblas', '-pthread',
               '-Wl,-rpath,' + str(args.runtime / 'lib'),
               '-Wl,-rpath,' + str(args.prefix / 'lib'), '-o', str(binary)]
    (out / 'command.json').write_text(json.dumps(command, indent=2) + '\n')
    with (out / 'build.log').open('w') as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    env = os.environ.copy()
    env['LD_LIBRARY_PATH'] = str(args.runtime / 'lib') + ':' + env.get('LD_LIBRARY_PATH', '')
    rows = []
    for ranks in (1, 2, 4, 8):
        run = [str(args.prefix / 'bin/mpirun'), '-np', str(ranks),
               '--bind-to', 'core', '--map-by', 'core', str(binary)]
        result = subprocess.run(run, capture_output=True, text=True, env=env)
        (out / f'np{ranks}.jsonl').write_text(result.stdout)
        (out / f'np{ranks}.stderr').write_text(result.stderr)
        result.check_returncode()
        batch = [json.loads(line) for line in result.stdout.splitlines()]
        if len(batch) != 3 or not all(r['valid'] and r['serial_difference'] == 0
                                      for r in batch):
            raise ValueError('spectrum result differs from the serial reference')
        rows.extend(batch)
    seconds = {str(n): statistics.median(r['seconds'] for r in rows if r['ranks'] == n)
               for n in (1, 2, 4, 8)}
    report = {'measurements': rows, 'median_seconds': seconds,
              'speedup': {n: seconds['1'] / t for n, t in seconds.items()},
              'source_revision': source['source_revision'],
              'source_archive_sha256': digest(args.archive),
              'runtime_manifest_sha256': digest(args.runtime / 'runtime.json'),
              'benchmark_sha256': digest(benchmark), 'binary_sha256': digest(binary),
              'slurm_job_id': os.environ.get('SLURM_JOB_ID'), 'command': command}
    (out / 'result.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({'median_seconds': seconds, 'speedup': report['speedup']}))


if __name__ == '__main__':
    main()
