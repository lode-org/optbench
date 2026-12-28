#!/usr/bin/env python3
"""Run public GP searches with the publication inputs and native oracle."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

from eon_classical import (
    _library_env, _terminate_client, load_config, pin_source_root, pin_validator_path,
    stage_endpoints, task_rows, total_oracle_calls,
)

ADAPTERS = {
    'catlearn': 'run_mlneb_cell.py',
    'aenet': 'run_aenet_gpr_cell.py',
    'gpatom-neb': 'run_gpatom_aidneb_cell.py',
    'gpr-calculator': 'run_gpr_calculator_cell.py',
}


REFERENCE_ADAPTERS = {"sella": "run_reference_cell.py",
                      "mlfsm": "run_reference_cell.py"}


def tasks(cfg):
    rows = task_rows(cfg)
    for row in rows:
        if row['method'] not in {**ADAPTERS, **REFERENCE_ADAPTERS}:
            raise ValueError('unknown public baseline method')
        expected = 'birkholz' if row['method'] == 'sella' else 'baker'
        if row['set'] != expected:
            raise ValueError("Sella requires the Birkholz point-search panel"
                             if row["method"] == "sella" else
                             f"{row['method']} is a Baker path method")
        if Path(row['model']).suffix != '.pt2':
            raise ValueError('public baseline campaigns require a compiled oracle package')
    return rows


def cell_command(task, cfg, dest, scripts=None):
    scripts = scripts or Path(__file__).resolve().parent
    client, num = cfg['public_gp'], cfg['numerics']
    method = task['method']
    command = [client['python'], str(scripts / {**ADAPTERS, **REFERENCE_ADAPTERS}[method]),
               '--label', task['label'], '--panel', task['set'],
               '--reactant', str(dest / ('pos.con' if method == 'sella' else 'reactant.con')),
               '--product', str(dest / 'product.con'), '--model', task['model'],
               '--charge', str(task['charge']), '--spin', str(task['spin']),
               '--task-name', num['task'], '--out', str(dest / 'run.json'),
               '--work-dir', str(dest / 'search'), '--fmax', str(num['fmax']),
               '--n-images', str(num['images']),
               '--validation-wall-s', str(cfg['validation']['timeout_s']),
               '--wall-s', str(cfg['resources']['search_timeout_s'])]
    if method in REFERENCE_ADAPTERS:
        command += ['--method', method, '--steps', str(num['max_iterations']),
                    '--seed', str(num['random_seed'])]
    if method in ('catlearn', 'aenet', 'gpatom-neb'):
        command += ['--ml-steps', str(num['ml_steps'])]
    if method in ('catlearn', 'gpr-calculator'):
        command += ['--steps', str(num['max_iterations'])]
    if method == 'catlearn':
        command += ['--catlearn-root', client['packages'], '--backend', 'rgpot',
                    '--engine', client['engine_path'], '--schema', client['uma_schema']]
    elif method == 'gpr-calculator':
        command += ['--gpr-root', client['packages']]
    return command


def cell_environment(task, cfg):
    client = cfg['public_gp']
    env = _library_env(client['lib_dirs'], threads=cfg['resources']['cpus_per_process'])
    scripts = Path(__file__).resolve().parent
    repo = scripts.parents[2]
    env.update({
        'PATH': cfg['runtime']['prefix'] + '/bin:' + env.get('PATH', ''),
        'GPR_SOURCE_ROOT': cfg['native_source'],
        'GPR_SOURCE_REVISION': cfg['runtime']['source_revision'],
        'GPR_NATIVE_BUILD': cfg['native_build'],
        'GPR_UMA_ENGINE': client['engine_path'],
        'GPR_UMA_SCHEMA': client['uma_schema'],
        'GPR_UMA_PACKAGE': task['model'],
        'GPR_ORACLE_PYTHON_PREFIX': cfg['runtime']['prefix'],
        'GPR_ORACLE_TORCH_VERSION': client['torch_version'],
        'PYTHONPATH': os.pathsep.join([str(scripts), str(repo / 'scripts'),
                                     env.get('PYTHONPATH', '')]),
    })
    return env


def digest(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def fresh_cell_directory(dest):
    """An empty case directory; files of an earlier attempt are kept aside.

    Snakemake removes only the declared run.json before rerunning a cell, so
    an archive or trace left by an earlier attempt would otherwise be
    appended to. The earlier attempt moves to .attempts/<label>-<time>.
    """
    if dest.exists() and any(dest.iterdir()):
        attempts = dest.parent / '.attempts'
        attempts.mkdir(exist_ok=True)
        dest.rename(attempts / f"{dest.name}-{time.strftime('%Y%m%dT%H%M%S')}")
    dest.mkdir(parents=True, exist_ok=True)


def execute(task, root, cfg):
    started = time.perf_counter()
    dest = (root / task['set'] / task['method'] / task['label']).resolve()
    result = dest / 'run.json'
    if result.exists():
        raise FileExistsError(f'refusing to replace a measured cell: {result}')
    fresh_cell_directory(dest)
    client = cfg['public_gp']
    installation = Path(client['environment'])
    installed = json.loads(installation.read_text())
    if Path(installed['base_prefix']).resolve() != Path(cfg['runtime']['prefix']).resolve():
        raise ValueError('baseline installation does not inherit the production Python')
    if installed['torch_version'] != client['torch_version']:
        raise ValueError('baseline installation does not match the Torch pin')
    endpoints = Path(task['endpoints']) / task['label']
    stage_endpoints(endpoints / 'reactant.con', endpoints / 'product.con', dest,
                    float(cfg['numerics']['molecular_box_A']))
    seed = None
    if task['method'] == 'sella':
        from eon_seed import stage_publication_seed

        pin_source_root(cfg)
        pin_validator_path(cfg)
        seed = stage_publication_seed(
            Path(__file__).resolve().parents[3], task['label'],
            dest / 'reactant.con', dest, 0.0,
            retained_root=cfg['birkholz']['retained_root'])
    command = cell_command(task, cfg, dest)
    launcher = client.get('launcher', [])
    if not isinstance(launcher, list) or not all(isinstance(x, str) for x in launcher):
        raise ValueError('public baseline launcher must be an argument list')
    argv = [*launcher, *command]
    timeout = cfg['resources']['search_timeout_s'] + cfg['validation']['timeout_s'] + 60
    timed_out = False
    with (dest / 'search.log').open('w') as log:
        proc = subprocess.Popen(argv, cwd=dest, env=cell_environment(task, cfg),
                                stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            returncode = proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            timed_out = True
            _terminate_client(proc)
            returncode = proc.poll()
    if result.is_file():
        record = json.loads(result.read_text())
    else:
        record = {'label': task['label'], 'panel': task['set'], 'calls': None,
                  'accepted': None, 'ok': False, 'error': 'adapter wrote no result'}
    if timed_out or returncode not in (0, 3):
        record['accepted'] = False
        record['ok'] = False
        record['error'] = record.get('error') or (
            'pipeline timeout' if timed_out else f'adapter exited {returncode}')
    if seed is not None:
        record['seed_preparation'] = seed
        record['search_start'] = 'retained publication band peak'
        record['seed_geometry_sha256'] = digest(dest / 'pos.con')
        record['calls_including_preparation'] = total_oracle_calls(
            record.get('search_calls'), seed, record.get('calls_validation'))
    record.update({
        'method': task['method'], 'argv': argv, 'returncode': returncode,
        'pipeline_timed_out': timed_out, 'pipeline_wall_s': time.perf_counter() - started,
        'repro_revision': os.environ.get('GPR_REPRO_REVISION'),
        'environment_sha256': digest(installation),
        'input_sha256': {name: digest(dest / name)
                         for name in ('reactant.con', 'product.con')},
        'source_pins': {name: value['revision']
                        for name, value in installed['sources'].items()},
    })
    result.write_text(json.dumps(record, indent=2) + '\n')
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('plan', 'execute'))
    parser.add_argument('--config', required=True, type=Path)
    parser.add_argument('--tasks', required=True, type=Path)
    parser.add_argument('--root', type=Path)
    parser.add_argument('--index', type=int)
    args = parser.parse_args(argv)
    cfg = load_config(args.config)
    if args.action == 'plan':
        args.tasks.parent.mkdir(parents=True, exist_ok=True)
        args.tasks.write_text(json.dumps(tasks(cfg), indent=2) + '\n')
    else:
        if args.root is None or args.index is None:
            parser.error('execute requires --root and --index')
        planned = json.loads(args.tasks.read_text())
        if planned != tasks(cfg):
            raise ValueError('task plan differs from the campaign configuration')
        execute(planned[args.index], args.root, cfg)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
