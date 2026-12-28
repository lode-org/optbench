#!/usr/bin/env python3
"""Self-check: a dead gprd must still leave result.json and obs-archive."""
import json, subprocess, sys, tempfile, pathlib
root = pathlib.Path(__file__).resolve().parent
with tempfile.TemporaryDirectory() as td:
    d = pathlib.Path(td)
    (d / 'pos.con').write_text('x')
    (d / 'direction.dat').write_text('1 0 0\n')
    (d / 'params.bin').write_text('x')
    (d / 'model.pt2').write_text('x')
    cell = d / 'dimer' / '03_hcn'
    out = cell / 'result.json'
    rc = subprocess.run([
        sys.executable, str(root / 'run_hermes_cell.py'),
        '--cell', str(cell), '--arm', 'gp_dimer', '--kind', 'gp',
        '--driver', '/nonexistent/gprd',
        '--pos', str(d / 'pos.con'),
        '--direction', str(d / 'direction.dat'),
        '--params', str(d / 'params.bin'),
        '--model', str(d / 'model.pt2'),
        '--fmax', '0.05', '--out', str(out), '--timeout', '30',
    ], capture_output=True, text=True)
    assert rc.returncode == 0, ('runner must exit 0', rc.stderr[-300:])
    rec = json.loads(out.read_text())
    assert rec['ok'] is False and rec.get('reason'), rec
    assert (cell / 'obs-archive').is_dir(), 'runner must leave obs-archive'
    print('hermes runner self-check passed:', rec['reason'][:60])
