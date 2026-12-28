#!/usr/bin/env python3
"""Write timing, component and POP tables from completed native fit archives.

Usage: summarize_native_fit_scaling.py --output DIR ARCHIVE [ARCHIVE ...]
The input is the reproducer's fit-replay directory stored as a tar archive.
Profiled runs remain in runs.csv; medians use unprofiled repetitions only.
For one fixed workload, pop.csv pairs those medians with measured TALP
factors. Blank factors denote layouts without a TALP measurement.
"""

import argparse
import csv
import json
import re
import statistics
import tarfile
from collections import defaultdict
from pathlib import Path


def collect(path):
    rows = []
    with tarfile.open(path, mode="r|*") as archive:
        names = set()
        records = {}
        retained = ('/comparison/scaling.json', '/provenance.json', '/result.json',
                    '/runtime.json', '/fit.log', '/gprd-talp.json')
        # Gzip seeking replays decompression. Retain the small reports in one
        # sequential pass and leave model packages and observation stores on disk.
        for member in archive:
            names.add(member.name)
            if member.isfile() and member.name.endswith(retained):
                records[member.name] = archive.extractfile(member).read().decode()
        indexes = [name for name in names if name.endswith('/comparison/scaling.json')]
        if len(indexes) != 1:
            raise ValueError('expected one native fit scaling index')
        index_path = indexes[0]
        root = index_path.removesuffix('/comparison/scaling.json')

        def read(name):
            return records[name]

        index = json.loads(read(index_path))
        provenance = json.loads(read(root + '/provenance.json'))
        plan = index['plan']
        arguments = provenance.get('arguments', [])
        cell = (Path(arguments[arguments.index('--case') + 1]).name
                if '--case' in arguments else '')
        expected = len(plan['layouts']) * plan['repetitions'] + 2 * len(plan.get('profiles', []))
        if len(index['runs']) != expected:
            raise ValueError('native fit scaling plan is incomplete')
        for run in index['runs']:
            if run.get('exit_code') != 0 or run.get('numerics_validated') is not True:
                raise ValueError('native fit run is incomplete or unvalidated: ' + run['name'])
            if run.get('baseline_matches_candidate') is False:
                raise ValueError('paired native fit changed numerical results: ' + run['name'])
            nodes, ranks, threads = run['layout']
            variants = ('baseline', 'corrected') if 'baseline_matches_candidate' in run else ('corrected',)
            for variant in variants:
                folder = root + '/comparison/' + run['name'] + '/' + variant
                report = json.loads(read(folder + '/result.json'))
                runtime = json.loads(read(folder + '/runtime.json'))
                metrics = report['fit_phase_metrics_by_rank']
                if report['returncode'] != 0 or report['oracle_calls'] != 0 or report['optimizer_failed']:
                    raise ValueError('fit replay failed or called the oracle')
                if not report['full_data_requested'] or len(metrics) != ranks:
                    raise ValueError('fit workload or rank count differs from the request')
                counts = {(m['objective_count'], m['objective_rows']) for m in metrics}
                if len(counts) != 1:
                    raise ValueError('rank objective counts differ')
                objectives, objective_rows = counts.pop()
                row = dict(archive=Path(path).name, job=run.get('source_job') or provenance['slurm_job_id'],
                           execution_job=provenance['slurm_job_id'], reused_from=run.get('reused_from', ''), cell=cell,
                           run=run['name'], variant=variant, nodes=nodes, ranks=ranks,
                           threads=threads, cores=ranks * threads, profile=run['profile'] or '',
                           observations=report['observations'], matrix_rows=objective_rows // objectives,
                           objective_count=objectives, oracle_calls=0, fit_seconds=report['fit_seconds'],
                           seconds_per_objective=report['fit_seconds'] / objectives,
                           rss_peak_mb=max(m['rss_peak_mb'] for m in metrics),
                           library_sha256=runtime['gp_library_sha256'])
                fit_log = read(folder + '/fit.log')
                arithmetic = re.search(r'^\[startup\] linalg mode=(\S+)', fit_log, re.MULTILINE)
                row['linalg_mode'] = arithmetic[1] if arithmetic else ''
                row['source_revision'] = (provenance.get('source_revision') or
                                          provenance.get('source_checkout_revision') or '')
                for m in re.finditer(r'(covariance|factor|posterior|alpha_solve|inverse_cache|const_cf|sexpat_cf)=([0-9.eE+-]+)s', fit_log):
                    row[m[1] + '_seconds'] = float(m[2])
                talp_path = folder + '/gprd-talp.json'
                if talp_path in names:
                    factors = json.loads(read(talp_path))['Application']['Global']
                    for key in ('elapsedTime', 'mpiParallelEfficiency', 'mpiLoadBalance',
                                'mpiCommunicationEfficiency', 'numMpiCalls'):
                        row[key] = factors[key]
                rows.append(row)
    return rows


def summarize(rows):
    groups = defaultdict(list)
    keys = ('archive', 'variant', 'cell', 'source_revision', 'linalg_mode', 'observations',
            'matrix_rows', 'nodes', 'ranks', 'threads', 'cores', 'objective_count')
    for row in rows:
        if not row['profile']:
            groups[tuple(row[k] for k in keys)].append(row)
    summaries = []
    for values, members in sorted(groups.items()):
        row = dict(zip(keys, values))
        times = [m['fit_seconds'] for m in members]
        row.update(repetitions=len(times), median_seconds=statistics.median(times),
                   min_seconds=min(times), max_seconds=max(times),
                   seconds_per_objective=statistics.median(times) / row['objective_count'])
        for key in ('covariance', 'factor', 'posterior', 'alpha_solve', 'inverse_cache', 'const_cf', 'sexpat_cf'):
            field = key + '_seconds'
            if all(field in m for m in members):
                row[field] = statistics.median(m[field] for m in members)
        summaries.append(row)
    references = {(r['archive'], r['variant'], r['linalg_mode'], r['observations']): r['median_seconds']
                  for r in summaries if r['cores'] == 1}
    for row in summaries:
        reference = references.get((row['archive'], row['variant'], row['linalg_mode'], row['observations']))
        if reference is not None:
            row['strong_speedup'] = reference / row['median_seconds']
            row['strong_efficiency'] = row['strong_speedup'] / row['cores']
    return summaries


def pop_rows(rows, summaries):
    """Pair unprofiled timing medians with TALP measurements of the same fit."""
    keys = ('archive', 'variant', 'cell', 'source_revision', 'linalg_mode',
            'observations', 'nodes', 'ranks', 'threads')
    identity = lambda row: tuple(row[key] for key in keys)
    profiles = {identity(row): row for row in rows if row['profile'] == 'talp'}
    result = []
    for summary in summaries:
        row = dict(summary, fit_s=summary['median_seconds'])
        profile = profiles.get(identity(summary), {})
        row['talp_run'] = profile.get('run', '')
        row['profile_fit_s'] = profile.get('fit_seconds', '')
        for target, source in (('parallel_eff', 'mpiParallelEfficiency'),
                               ('load_balance', 'mpiLoadBalance'),
                               ('comm_eff', 'mpiCommunicationEfficiency'),
                               ('mpi_calls', 'numMpiCalls')):
            row[target] = profile.get(source, '')
        result.append(row)
    return result


def write_csv(path, rows):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('archives', nargs='+', type=Path)
    args = parser.parse_args()
    rows = [row for path in args.archives for row in collect(path)]
    args.output.mkdir(parents=True, exist_ok=True)
    write_csv(args.output / 'runs.csv', rows)
    summaries = summarize(rows)
    write_csv(args.output / 'summary.csv', summaries)
    if len({(row['observations'], row['matrix_rows'], row['objective_count'])
            for row in summaries}) == 1:
        write_csv(args.output / 'pop.csv', pop_rows(rows, summaries))


if __name__ == '__main__':
    main()
