#!/usr/bin/env python3
"""Record the allocated GPU visibility, driver, and CUDA runtime digests."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import subprocess


def cuda_library(prefix: Path, name: str) -> Path:
    for directory in (prefix / 'lib64', prefix / 'lib'):
        direct = directory / name
        if direct.is_file():
            return direct.resolve()
        versions = {path.resolve() for path in directory.glob(name + '.[0-9]*')
                    if path.is_file()}
        if len(versions) == 1:
            return versions.pop()
        if len(versions) > 1:
            raise RuntimeError(f'ambiguous CUDA library {name} under {directory}')
    raise FileNotFoundError(f'{name} under {prefix}')


def main():
    selected_prefix = os.environ.get('GPR_GPU_PREFIX')
    prefix = Path(selected_prefix) if selected_prefix else None
    visible = os.environ.get('CUDA_VISIBLE_DEVICES')
    if not visible or len(visible.split(',')) != 1:
        raise RuntimeError(f'one allocated CUDA device is required, got {visible!r}')
    libraries = {}
    for name in (() if prefix is None else ('libcusolver.so', 'libcudart.so', 'libcublas.so',
                 'libcublasLt.so', 'libnvJitLink.so')):
        path = cuda_library(prefix, name)
        with path.open('rb') as stream:
            checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
        libraries[name] = {'path': str(path), 'sha256': checksum}
    kernels = [os.environ[name] for name in
               ('GPR_ENVIRONMENT_GPU_LIBRARY', 'GPR_KERNEL_FLOAT_LIB', 'GPR_TRAINING_PRODUCT_LIB') if os.environ.get(name)]
    for kernel in kernels:
        path = Path(kernel).resolve()
        with path.open('rb') as stream:
            checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
        libraries[path.name] = {'path': str(path), 'sha256': checksum}
        dependencies = subprocess.check_output(['ldd', kernel], text=True)
        if 'not found' in dependencies:
            raise RuntimeError('GPU kernel has unresolved dependencies')
        for line in dependencies.splitlines():
            fields = line.split()
            if len(fields) < 3 or fields[1] != '=>':
                continue
            if not fields[0].startswith(('libcuda', 'libcublas', 'libnv', 'libpg')):
                continue
            path = Path(fields[2]).resolve()
            with path.open('rb') as stream:
                checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
            libraries[fields[0]] = {'path': str(path), 'sha256': checksum}
    if prefix is None and not kernels:
        raise ValueError('GPU capture requires a runtime prefix or environment kernel')
    device = subprocess.check_output(
        ['nvidia-smi', '--query-gpu=index,uuid,name,driver_version',
         '--format=csv,noheader'], text=True
    )
    print(json.dumps({
        'cuda_visible_devices': visible,
        'allocated_cuda_visible_devices': os.environ.get('GPR_ALLOCATED_CUDA_DEVICES', visible),
        'cuda_device_order': os.environ.get('CUDA_DEVICE_ORDER'),
        'slurm_job_gpus': os.environ.get('SLURM_JOB_GPUS'),
        'slurm_step_gpus': os.environ.get('SLURM_STEP_GPUS'),
        'cuda_libraries': libraries,
        'devices': device.strip().splitlines(),
    }, indent=2))


if __name__ == '__main__':
    main()
