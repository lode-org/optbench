#!/usr/bin/env python3
"""Self-check: a dead driver must still leave a result row.

A run that leaves no file behind is indistinguishable downstream from a
run nobody started, and the aggregate then averages over whatever
remains while reporting it as though every cell had been attempted.
"""
# the runner must always leave a result file, including when the driver dies
import json, subprocess, sys, tempfile, pathlib
root = pathlib.Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as td:
    d = pathlib.Path(td)
    (d/'r.con').write_text('x'); (d/'p.con').write_text('x')
    out = d/'res.json'
    rc = subprocess.run([sys.executable, str(root/'run_matrix_cell.py'),
        '--cell', str(d/'pinned'/'gp'/'01_hcn'), '--arm', 'gp', '--kind', 'gp',
        '--driver', '/nonexistent/gprn', '--reactant', str(d/'r.con'),
        '--product', str(d/'p.con'), '--out', str(out), '--timeout', '30'],
        capture_output=True, text=True)
    assert rc.returncode == 0, ('runner must exit 0', rc.stderr[-300:])
    assert out.is_file(), 'a dead driver must still leave a result'
    rec = json.loads(out.read_text())
    assert rec['ok'] is False and rec.get('reason'), rec
    assert rec['arm'] == 'gp' and rec['label'] == '01_hcn', rec
    archive = d / 'pinned' / 'gp' / '01_hcn' / 'obs-archive'
    assert archive.is_dir(), 'runner must leave obs-archive so snakemake keeps result.json'
    print('runner self-check passed: missing driver ->', rec['reason'][:60])
