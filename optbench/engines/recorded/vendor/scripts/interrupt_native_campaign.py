#!/usr/bin/env python3
"""Finalize stopped native campaign records with conservative call accounting."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re
import sys


def finalize(root: Path, reason: str) -> None:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'umaRuns/workflow/scripts'))
    from run_native_case import dimer_calls_complete, oracle_calls

    for path in sorted(root.rglob('result.json')):
        record = json.loads(path.read_text())
        if record.get('passed') or record.get('status') != 'running':
            continue
        for stage, directory, program in (('band', 'band', 'gprn'), ('dimer', 'saddle', 'gprd')):
            log = path.parent / directory / f'{program}.log'
            if not log.is_file():
                continue
            text = log.read_text()
            data = record.setdefault(stage, {})
            calls = oracle_calls(text, program)
            complete = 'Oracle calls (to convergence):' in text
            if program == 'gprd':
                complete = dimer_calls_complete(text)
                seeded = re.search(r'Seeded (\d+) of \d+ archived observations', text)
                training = re.findall(r'Full-data rebuild: assemble observations n=(\d+)', text)
                if not complete and seeded and training:
                    admitted = max(map(int, training)) - int(seeded.group(1))
                    calls = max(calls or 0, admitted)
                    data['call_bound_basis'] = {
                        'largest_training_set': max(map(int, training)),
                        'imported_observations': int(seeded.group(1)),
                    }
            if calls is not None:
                data['calls'] = max(data.get('calls') or 0, calls)
            data['calls_complete'] = complete
            data['calls_lower_bound'] = not complete
        stages = [record[name] for name in ('band', 'dimer') if name in record]
        measured = [stage.get('calls') for stage in stages]
        record['search_calls'] = sum(value for value in measured if value is not None)
        record['search_calls_lower_bound'] = (
            any(value is None for value in measured)
            or any(not stage.get('calls_complete', False) for stage in stages)
        )
        record['search_wall_s'] = sum(stage.get('wall_s', 0) for stage in stages)
        record['search_wall_s_lower_bound'] = True
        record['status'] = 'interrupted'
        record['error'] = reason
        path.write_text(json.dumps(record, indent=2) + '\n')
        print(json.dumps({'label': record['case']['label'],
                          'search_calls': record['search_calls'],
                          'lower_bound': record['search_calls_lower_bound']}))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--reason', required=True)
    args = parser.parse_args()
    finalize(args.root, args.reason)


if __name__ == '__main__':
    main()
