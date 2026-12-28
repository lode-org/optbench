#!/usr/bin/env python3
"""Package and verify the scientific reproduction payload described by a publication config."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path, PurePosixPath
import subprocess
import tarfile

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = ROOT / 'config/publication_c555918f7.json'
PANEL_FIELDS = ('cells', 'force_converged', 'independently_certified',
                'stage_wall_allowance_s', 'shared_wall_allowance_s')
HIDDEN_KEPT = ('.cargo', '.github')


def load_config(path):
    config = json.loads(Path(path).read_text())
    for key in ('source', 'runtime', 'saddle', 'campaigns'):
        if key not in config:
            raise ValueError(f'Publication config lacks {key}: {path}')
    if config['source'].get('mode') not in ('snapshot', 'git'):
        raise ValueError('Source mode must be snapshot or git')
    return config


def datasets(config):
    return [*config['campaigns'].values(), *config.get('datasets', [])]


def digest(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def safe_name(name):
    path = PurePosixPath(name)
    if path.is_absolute() or '..' in path.parts or str(path) != name or not path.parts:
        raise ValueError(f'Unsafe archive path: {name}')
    return path


def json_bytes(value):
    return (json.dumps(value, indent=2, sort_keys=True) + '\n').encode()


def hidden(parts, isdir):
    directories = parts if isdir else parts[:-1]
    return any(p.startswith('.') and p not in HIDDEN_KEPT for p in directories)


def normalised(entry):
    entry.uid = entry.gid = entry.mtime = 0
    entry.uname = entry.gname = ''
    return entry


def wrap_pins(repository, revision):
    """Git revisions pinned by the meson wraps of one source revision."""
    names = subprocess.check_output(['git', '-C', str(repository), 'ls-tree', '--name-only',
                                     revision, 'subprojects/'], text=True).split()
    pins = {}
    for name in sorted(n for n in names if n.endswith('.wrap')):
        text = subprocess.check_output(['git', '-C', str(repository), 'show', f'{revision}:{name}'], text=True)
        fields, section = {}, None
        for line in text.splitlines():
            line = line.strip()
            if line.startswith('['):
                section = line
            elif section == '[wrap-git]' and '=' in line and not line.startswith('#'):
                key, value = (part.strip() for part in line.split('=', 1))
                fields[key] = value
        if 'revision' in fields:
            directory = fields.get('directory', PurePosixPath(name).stem)
            pins[f'subprojects/{directory}/'] = fields['revision']
    return pins


def clean_source(root, source, repository=None):
    output = root / source['path']
    output.parent.mkdir(parents=True, exist_ok=True)
    omitted = 0
    if source['mode'] == 'snapshot':
        original = root / source['original']
        if digest(original) != source['original_sha256']:
            raise ValueError('Original source snapshot differs from the recorded build')
        stream = original.open('rb')
    else:
        repository = repository or source.get('repository')
        if repository is None:
            raise ValueError('A git-mode source needs --source-repo')
        repository = Path(repository).expanduser()
        commit = subprocess.check_output(['git', '-C', str(repository), 'rev-parse', '--verify',
                                          f"{source['revision']}^{{commit}}"], text=True).strip()
        if commit != source['revision']:
            raise ValueError('Source repository resolves a different revision')
        tree = subprocess.check_output(['git', '-C', str(repository), 'rev-parse',
                                        f'{commit}^{{tree}}'], text=True).strip()
        generated = dict(source_revision=commit, source_tree=tree,
                         subprojects=wrap_pins(repository, commit))
        stream = io.BytesIO(subprocess.check_output(['git', '-C', str(repository), 'archive',
                                                     '--format=tar', commit]))
    with stream as source_stream, output.open('wb') as raw:
        with tarfile.open(fileobj=source_stream) as archive, gzip.GzipFile(fileobj=raw, mode='wb', filename='', mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode='w|') as target:
                for entry in archive:
                    if hidden(PurePosixPath(entry.name).parts, entry.isdir()):
                        omitted += int(entry.isfile())
                        continue
                    if source['mode'] == 'git' and entry.name == 'source-provenance.json':
                        raise ValueError('Source revision already carries source-provenance.json')
                    target.addfile(normalised(entry), archive.extractfile(entry) if entry.isfile() else None)
                if source['mode'] == 'git':
                    data = json_bytes(generated)
                    entry = normalised(tarfile.TarInfo('source-provenance.json'))
                    entry.size, entry.mode = len(data), 0o644
                    target.addfile(entry, io.BytesIO(data))
    with tarfile.open(output) as archive:
        provenance = json.load(archive.extractfile('source-provenance.json'))
    if provenance['source_revision'] != source['revision']:
        raise ValueError('Source tag and bundled source differ')
    record = dict(path=source['path'], sha256=digest(output), omitted_nonbuild_hidden_files=omitted, **provenance)
    if source['mode'] == 'snapshot':
        record['original_sha256'] = source['original_sha256']
    else:
        record['archived_from'] = 'git archive'
    return record


def check_workflow(root, campaign):
    launches = list((root / campaign).glob('launch-*.json'))
    if len(launches) != 1:
        raise ValueError(f'Expected one retained launch: {campaign}')
    launch = json.loads(launches[0].read_text())
    for name, expected in launch['workflow_files_sha256'].items():
        if digest(root / campaign / 'workflow' / name) != expected:
            raise ValueError(f'Frozen workflow differs: {campaign}/{name}')
    return launch


def panel(root, path, launch, overrides, revision=None):
    """Panel counts from the campaign records, with explicit config values taking precedence."""
    values = dict(path=path, cells=len(launch['labels']),
                  stage_wall_allowance_s=launch.get('stage_timeout_s'),
                  shared_wall_allowance_s=launch.get('case_timeout_s') or None)
    summary_path = root / path / 'force-summary.json'
    if summary_path.is_file():
        summary = json.loads(summary_path.read_text())
        if summary['requested_cases'] != values['cells']:
            raise ValueError(f'Force summary and launch disagree on cell count: {path}')
        if revision is not None and summary.get('source_revisions', [revision]) != [revision]:
            raise ValueError(f'Force summary names another source revision: {path}')
        values.update(force_converged=summary['force_converged_cases'],
                      independently_certified=summary['saddle_certified_cases'])
    values.update(overrides)
    missing = [field for field in PANEL_FIELDS if field not in values]
    if missing:
        raise ValueError(f'Panel {path} lacks {", ".join(missing)} in records and config')
    return values


def runtime_record(root, runtime):
    path = root / runtime['path']
    if digest(path) != runtime['sha256']:
        raise ValueError(f"Software archive differs: {runtime['path']}")
    record = dict(path=runtime['path'], sha256=runtime['sha256'])
    if 'runtime_json_sha256' in runtime:
        with tarfile.open(path) as archive:
            data = archive.extractfile(runtime['runtime_json']).read()
        if hashlib.sha256(data).hexdigest() != runtime['runtime_json_sha256']:
            raise ValueError(f"Runtime manifest differs: {runtime['runtime_json']}")
        record.update(runtime_json=runtime['runtime_json'], runtime_json_sha256=runtime['runtime_json_sha256'],
                      source_revision=json.loads(data).get('source_revision'))
    return record


class Payload:
    def __init__(self, target):
        self.target = target
        self.files = {}

    def add(self, name, stream, size, mode=0o644):
        safe_name(name)
        if name in self.files or name == 'MANIFEST.json':
            raise ValueError(f'Duplicate archive path: {name}')
        checksum = hashlib.file_digest(stream, 'sha256').hexdigest()
        stream.seek(0)
        entry = tarfile.TarInfo(name)
        entry.size, entry.mode = size, mode
        self.target.addfile(entry, stream)
        self.files[name] = dict(sha256=checksum, size=size)

    def file(self, root, name):
        path = root / name
        if path.is_symlink():
            path.resolve().relative_to(root.resolve())
        with path.open('rb') as stream:
            self.add(name, stream, path.stat().st_size, path.stat().st_mode & 0o777)


def repro_revision(root, tag=None, revision=None):
    if (tag is None) == (revision is None):
        raise ValueError('Give exactly one of a repro tag or a repro revision')
    ref = f'refs/tags/{tag}^{{commit}}' if tag else f'{revision}^{{commit}}'
    return subprocess.check_output(['git', '-C', str(root), 'rev-parse', '--verify', ref], text=True).strip()


def create(root, output, tag=None, config=None, revision=None, source_repo=None):
    config = load_config(config or DEFAULT_CONFIG)
    source_config, saddle = config['source'], config['saddle']
    campaigns = config['campaigns']
    retained = datasets(config)
    revision = repro_revision(root, tag, revision)
    inputs = json.loads((root / 'analysis/publication/inputs.json').read_text())
    for name, expected in inputs.items():
        if digest(root / 'data' / name) != expected:
            raise ValueError(f'External input differs: {name}')
    runtime = runtime_record(root, config['runtime'])
    if runtime.get('source_revision', source_config['revision']) != source_config['revision']:
        raise ValueError('Runtime was built from another source revision')
    if digest(root / saddle['path']) != saddle['sha256']:
        raise ValueError(f"Software archive differs: {saddle['path']}")
    launches = {key: check_workflow(root, value) for key, value in campaigns.items()}
    for key, launch in launches.items():
        if 'runtime_json_sha256' in runtime and launch.get('runtime_sha256') != runtime['runtime_json_sha256']:
            raise ValueError(f'Campaign ran another runtime: {key}')
        if source_config['mode'] == 'git' and launch.get('source_revision') != source_config['revision']:
            raise ValueError(f'Campaign ran another source revision: {key}')
    panels = {key: panel(root, campaigns[key], launches[key], config.get('panels', {}).get(key, {}),
                         source_config['revision'] if source_config['mode'] == 'git' else None)
              for key in campaigns}
    for key, expected in config.get('expect', {}).items():
        for field, value in expected.items():
            if panels[key][field] != value:
                raise ValueError(f'Panel {key} {field} is {panels[key][field]}, config expects {value}')
    source = clean_source(root, source_config, source_repo)
    snapshot = subprocess.check_output(['git', '-C', str(root), 'archive', '--format=tar', revision])
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open('xb') as raw, gzip.GzipFile(fileobj=raw, mode='wb', filename='', mtime=0, compresslevel=1) as compressed:
        with tarfile.open(fileobj=compressed, mode='w|') as target:
            payload = Payload(target)
            with tarfile.open(fileobj=io.BytesIO(snapshot)) as archive:
                for entry in archive:
                    if entry.isfile():
                        payload.add(entry.name, archive.extractfile(entry), entry.size, entry.mode)
                    elif not entry.isdir():
                        raise ValueError(f'Unexpected workflow archive member: {entry.name}')
            extra = {str(Path('data') / name) for name in inputs}
            extra.update([source['path'], runtime['path'], saddle['path']])
            for relative in retained:
                directory = root / relative
                if not directory.is_dir() or not any(directory.iterdir()):
                    raise ValueError(f'Missing retained dataset: {relative}')
                extra.update(str(p.relative_to(root)) for p in directory.rglob('*') if p.is_file()
                             and '__pycache__' not in p.parts and p.suffix != '.pyc')
            for name in sorted(extra - payload.files.keys()):
                payload.file(root, name)
            for name, expected in inputs.items():
                if payload.files['data/' + name]['sha256'] != expected:
                    raise ValueError(f'Input changed during packaging: {name}')
            manifest = dict(format_version=1,
                purpose='Scientific inputs, software, workflows, results and figures; no manuscript or correspondence',
                software={'gpr_optim': dict(tag=source_config['tag'], **source),
                          'gpr_optim_repro': dict(tag=tag, revision=revision),
                          'rgsaddle': dict(tag=saddle['tag'], revision=saddle['revision'],
                                           path=saddle['path'], sha256=saddle['sha256']),
                          'runtime': runtime},
                panels=panels,
                external_inputs={'count': len(inputs), 'manifest': 'analysis/publication/inputs.json',
                                 'potential': config.get('potential', 'UMA-S-1.1, omol, CPU AOTInductor'),
                                 'license': 'analysis/publication/UMA-LICENSE.txt',
                                 'acceptable_use': 'analysis/publication/UMA-USE-POLICY.txt'},
                datasets=retained, files=payload.files)
            data = json_bytes(manifest)
            entry = tarfile.TarInfo('MANIFEST.json'); entry.size = len(data)
            target.addfile(entry, io.BytesIO(data))
    return dict(archive=output.name, sha256=digest(output), bytes=output.stat().st_size,
                files=len(manifest['files']), tags={key: val['tag'] for key, val in manifest['software'].items() if 'tag' in val})


def verify(archive, extract=None):
    actual, manifest = {}, None
    if extract is not None:
        extract.mkdir(parents=True, exist_ok=False)
    with tarfile.open(archive, mode='r|*') as stream:
        for member in stream:
            safe_name(member.name)
            if not member.isfile() or member.name in actual or (member.name == 'MANIFEST.json' and manifest is not None):
                raise ValueError(f'Unexpected archive member: {member.name}')
            source = stream.extractfile(member)
            if member.name == 'MANIFEST.json':
                data = source.read(); manifest = json.loads(data)
                if extract is not None:
                    (extract / member.name).write_bytes(data)
                continue
            sha = hashlib.sha256()
            destination = None
            if extract is not None:
                path = extract / member.name
                path.parent.mkdir(parents=True, exist_ok=True)
                destination = path.open('xb')
            try:
                while block := source.read(1024 * 1024):
                    sha.update(block)
                    if destination is not None: destination.write(block)
            finally:
                if destination is not None:
                    destination.close(); path.chmod(member.mode & 0o777)
            actual[member.name] = dict(sha256=sha.hexdigest(), size=member.size)
    if manifest is None or manifest['files'] != actual:
        raise ValueError('Archive content differs from its complete manifest')
    return dict(archive=archive.name, sha256=digest(archive), bytes=archive.stat().st_size,
                files=len(actual), verified=True, panels=manifest['panels'],
                external_inputs=manifest['external_inputs']['count'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    create_parser = commands.add_parser('create')
    create_parser.add_argument('--root', type=Path, default=ROOT)
    create_parser.add_argument('--config', type=Path, default=DEFAULT_CONFIG,
                               help='publication config JSON (software, campaigns, panels)')
    reference = create_parser.add_mutually_exclusive_group(required=True)
    reference.add_argument('--tag', help='repro tag to archive')
    reference.add_argument('--revision', help='repro revision to archive as an untagged draft')
    create_parser.add_argument('--source-repo', type=Path,
                               help='gpr_optim checkout for a git-mode source (overrides the config)')
    create_parser.add_argument('--output', type=Path, required=True)
    verify_parser = commands.add_parser('verify')
    verify_parser.add_argument('archive', type=Path)
    verify_parser.add_argument('--extract', type=Path)
    verify_parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    if args.command == 'create':
        report = create(args.root, args.output, args.tag, args.config, args.revision, args.source_repo)
    else:
        report = verify(args.archive, args.extract)
        if args.report: args.report.write_bytes(json_bytes(report))
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
