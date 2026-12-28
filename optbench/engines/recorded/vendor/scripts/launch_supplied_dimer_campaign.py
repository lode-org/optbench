#!/usr/bin/env python3
"""Select archived dimer starts with the shared native campaign launcher."""
import argparse
import getpass
import json
import os
from pathlib import Path
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--host', choices=('terra', 'elja'), required=True)
    parser.add_argument('--campaign-name', default='supplied-dimer')
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    terra = args.host == 'terra'
    user = 'rgoswami' if terra else 'rog32'
    if getpass.getuser() != user:
        raise RuntimeError('deployment user differs from selected host')
    revision = '22a2b7767'
    source = root / f'software/native-{revision}'
    prefix = root.parent / 'gpr_optim/.pixi/envs/scalapack'
    env = os.environ.copy()
    if terra:
        env['SLURM_CONF'] = '/etc/slurm-llnl/slurm.conf'
    record_path = root / f'results/{args.campaign_name}-deployment/{args.host}.json'
    record_path.parent.mkdir(parents=True, exist_ok=True)
    payload = json.loads(record_path.read_text()) if record_path.exists() else {'launched': []}
    old = {'12163'} if terra else {'1813075', '1813076'}
    queue = subprocess.check_output(['squeue', '-h', '-r', '-u', user, '-o', '%i|%j|%T'], env=env, text=True)
    jobs = [row.split('|') for row in queue.splitlines() if row.split('|')[0].split('_')[0] in old]
    if any(row[1] != 'gpr-native44' for row in jobs):
        raise RuntimeError('replacement includes a different workload')
    payload.setdefault('replaced_jobs', jobs)
    payload['reason'] = 'Use supplied geometries for the single-ended benchmark, preserving the band campaigns and their consumed calls.'
    record_path.write_text(json.dumps(payload, indent=2) + '\n')
    targets = sorted({row[0].split('_')[0] for row in jobs})
    if targets:
        subprocess.run(['scancel', '--user', user, *targets], env=env, check=True)
        for _ in range(30):
            live = subprocess.check_output(['squeue', '-h', '-r', '-u', user, '-o', '%i'], env=env, text=True)
            if not any(row.split('_')[0] in old for row in live.splitlines()):
                break
            time.sleep(1)
        else:
            raise RuntimeError('replaced jobs are still terminating')
    for mode in (('cpu',) if terra else ('cpu', 'gpu')):
        if mode in payload['launched']:
            continue
        gpu = mode == 'gpu'
        manifest = root / f'umaRuns/config/native_{"gpu_" if gpu else ""}element_fitted_{revision}.json'
        config = json.loads(manifest.read_text())
        labels = [case['label'] for case in config['cells']
                  if (case['label'] in {'12_h2co', '14_hydro'}) == terra]
        if gpu:
            labels = ['14_hydro']
        command = [str(prefix / 'bin/python'), str(root / 'scripts/launch_native_campaign.py'),
                   '--repro', str(root), '--manifest', str(manifest), '--source', str(source),
                   '--build', str(source / 'build-native'), '--prefix', str(prefix),
                   '--output', str(root / f'results/{args.host}-{"gpu-" if gpu else ""}{args.campaign_name}-{revision}-birkholz'),
                   '--partition', 'gpu-8xA100' if gpu else ('cpu' if terra else 'any_cpu'),
                   '--set', 'birkholz', '--max-running', str(1 if gpu else (2 if terra else 18)),
                   '--memory', '24G' if gpu else '12G', '--cpu-slots-per-rank', '4',
                   '--mpi-ranks', '1', '--dimer-seed-directory', 'birkholz/dimer_fr',
                   '--labels', *labels]
        subprocess.run(command, env=env, check=True)
        payload['launched'].append(mode)
        record_path.write_text(json.dumps(payload, indent=2) + '\n')
    roots = [f'{args.host}-element-fitted-{revision}-birkholz']
    if not terra:
        roots.append(f'elja-gpu-element-fitted-{revision}-birkholz')
    for name in roots:
        subprocess.run([str(prefix / 'bin/python'), str(root / 'scripts/interrupt_native_campaign.py'),
                        '--root', str(root / 'results' / name), '--reason', payload['reason']], env=env, check=True)


if __name__ == '__main__':
    main()
