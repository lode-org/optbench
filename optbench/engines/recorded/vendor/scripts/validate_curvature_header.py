#!/usr/bin/env python3
"""Compile the committed smoother test block without replacing shared drivers."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--prefix', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--blas', action='store_true',
                        help='exercise the Eigen BLAS and LAPACKE backend')
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    source = output / 'source'
    with tarfile.open(args.archive) as archive:
        archive.extractall(source, filter='data')
    unit = source / 'tests/gpr/optimization/MeasuredCurvatureSpectrumTest.cpp'
    marker = '#include "../../../gpr/optimization/SmoothedCurvatureSpectrum.h"'
    before, separator, block = unit.read_text().partition(marker)
    if not separator:
        raise ValueError('smoother test block not found')
    generated = output / 'test_smoothed.cpp'
    generated.write_text('#include <gtest/gtest.h>\n#include <Eigen/Cholesky>\n'
                         '#include "gpr/optimization/SmoothedCurvatureSpectrum.h"\n'
                         + block.replace('"../../../gpr/', '"gpr/'))
    binary = output / 'test_smoothed'
    prefix = args.prefix.resolve()
    command = [str(prefix / 'bin/x86_64-conda-linux-gnu-c++'), '-std=c++20', '-O2',
               '-I' + str(source), '-I' + str(prefix / 'include/eigen3'),
               '-I' + str(prefix / 'include'), str(generated),
               '-L' + str(prefix / 'lib'), '-Wl,-rpath,' + str(prefix / 'lib'),
               '-lgtest', '-lgtest_main', '-pthread', '-o', str(binary)]
    if args.blas:
        command[1:1] = ['-DEIGEN_USE_BLAS', '-DEIGEN_USE_LAPACKE']
        command.append('-lopenblas')
    start = time.monotonic()
    with (output / 'build.log').open('w') as log:
        build = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    report = {'archive_sha256': hashlib.sha256(args.archive.read_bytes()).hexdigest(),
              'test_source_sha256': hashlib.sha256(unit.read_bytes()).hexdigest(),
              'blas': args.blas,
              'command': command, 'build_returncode': build.returncode,
              'build_wall_s': time.monotonic() - start,
              'slurm_job_id': os.environ.get('SLURM_JOB_ID')}
    status = build.returncode
    if not status:
        start = time.monotonic()
        with (output / 'tests.log').open('w') as log:
            test = subprocess.run([str(binary), '--gtest_output=json:' + str(output / 'tests.json')],
                                  stdout=log, stderr=subprocess.STDOUT)
        status = test.returncode
        report.update(test_returncode=status, test_wall_s=time.monotonic() - start,
                      binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    (output / 'result.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report), flush=True)
    raise SystemExit(status)


if __name__ == '__main__':
    main()
