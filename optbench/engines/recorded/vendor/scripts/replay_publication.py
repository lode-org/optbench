#!/usr/bin/env python3
"""Replay retained publication protocols with their exact source and inputs."""
import argparse
import hashlib
import json
import os
import shutil
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--panel', choices=['baker', 'birkholz'], default='baker')
    parser.add_argument('--label', help='one case label; otherwise run the whole selected panel')
    parser.add_argument('--runtime', type=Path, default=ROOT / 'build/publication-runtime')
    parser.add_argument('--output', type=Path, default=ROOT / 'results/replayed-publication')
    parser.add_argument('--install-only', action='store_true')
    args = parser.parse_args()
    metadata = json.loads((ROOT / 'MANIFEST.json').read_text())
    source, runtime = [metadata['software'][key] for key in ['gpr_optim', 'runtime']]
    destination = args.runtime.resolve()
    if not destination.exists():
        subprocess.run([sys.executable, str(ROOT / 'scripts/install_native_runtime.py'),
                        '--destination', str(destination), '--source-revision', source['source_revision'],
                        '--source-archive', str(ROOT / source['path']), '--source-sha256', source['sha256'],
                        '--runtime-archive', str(ROOT / runtime['path']), '--runtime-sha256', runtime['sha256']], check=True)
    installed = json.loads((destination / 'installation.json').read_text())
    if installed['source_revision'] != source['source_revision'] or installed['archives']['runtime']['sha256'] != runtime['sha256']:
        raise ValueError('Installed runtime differs from the publication artifact')
    build = destination / 'build-native'
    manifest = json.loads((build / 'runtime.json').read_text())
    for name, item in manifest['files'].items():
        if digest(build / name) != item['sha256']:
            raise ValueError(f'Installed runtime file differs: {name}')
    if args.install_only:
        print(json.dumps({'installed_files_verified': len(manifest['files'])})); return
    campaign = ROOT / metadata['panels'][args.panel]['path']
    config = json.loads((campaign / 'campaign.json').read_text())
    cells = [(i, cell) for i, cell in enumerate(config['cells'])
             if cell['set'] == args.panel and (args.label is None or cell['label'] == args.label)]
    if not cells:
        raise ValueError('The selected label is not in the retained panel')
    expected = json.loads((ROOT / 'analysis/publication/inputs.json').read_text())
    for name, checksum in expected.items():
        if digest(ROOT / 'data' / name) != checksum:
            raise ValueError(f'Publication input differs: {name}')
    launch = json.loads(next(campaign.glob('launch-*.json')).read_text())
    workflow = campaign / 'workflow'
    for name, checksum in launch['workflow_files_sha256'].items():
        if digest(workflow / name) != checksum:
            raise ValueError(f'Frozen workflow differs: {name}')
    args.output = args.output.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    for name in ('campaign.json', 'dimer.toml'):
        shutil.copy2(campaign / name, args.output / name)
    shutil.copytree(workflow, args.output / 'workflow', ignore=shutil.ignore_patterns('__pycache__', '*.pyc'))
    workflow = args.output / 'workflow'
    replay_launch = dict(set=args.panel, labels=[cell['label'] for _, cell in cells],
                         source_revision=source['source_revision'],
                         runtime_sha256=digest(build / 'runtime.json'),
                         workflow_files_sha256=launch['workflow_files_sha256'],
                         stage_timeout_s=120 if args.panel == 'baker' else 900,
                         case_timeout_s=0 if args.panel == 'baker' else 900,
                         original_launch_sha256=digest(next(campaign.glob('launch-*.json'))))
    (args.output / 'launch-replay.json').write_text(json.dumps(replay_launch, indent=2) + '\n')
    prefix = Path(sys.prefix)
    environment = dict(os.environ, GPR_SOURCE_ROOT=str(destination), GPR_REPRO_ROOT=str(ROOT),
                       GPR_WORKFLOW_ROOT=str(workflow), GPR_ENV_PREFIX=str(prefix),
                       GPR_BUILD_DIR=str(build), GPR_MPI_RANKS='4',
                       GPR_CAMPAIGN_OUTPUT=str(args.output),
                       GPR_CAMPAIGN_MANIFEST=str(args.output / 'campaign.json'),
                       GPR_CAMPAIGN_PARAMS=str(args.output / 'dimer.toml'),
                       GPR_STAGE_TIMEOUT='120' if args.panel == 'baker' else '900',
                       GPR_CASE_TIMEOUT='0' if args.panel == 'baker' else '900',
                       RGSADDLE_LIBRARY=str(build / 'lib/librgsaddle.so'))
    results = []
    for index, cell in cells:
        command = ['bash', str(workflow / 'scripts/native_campaign.sbatch'), str(index)]
        with (args.output / (cell['label'] + '.log')).open('w') as log:
            process = subprocess.run(command, env=environment, stdout=log, stderr=subprocess.STDOUT)
        result = args.output / args.panel / cell['label'] / 'result.json'
        record = json.loads(result.read_text()) if result.exists() else {}
        results.append(dict(label=cell['label'], returncode=process.returncode,
                            certified=record.get('passed', False), command=command,
                            result=str(result.relative_to(args.output))))
        (args.output / 'replay-summary.json').write_text(json.dumps(results, indent=2) + '\n')
    print(json.dumps(results, indent=2))
    if any(r['returncode'] for r in results):
        raise SystemExit(1)


if __name__ == '__main__':
    main()
