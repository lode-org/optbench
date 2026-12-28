#!/usr/bin/env bash
# Usage: build_paper_terra.sh [REPRO PREFIX ARCHIVE SHA256 REVISION]
set -euo pipefail
repro=${1:-${GPR_REPRO_ROOT:?}}
prefix=${2:-${GPR_PAPER_PREFIX:?}}
archive=${3:-${GPR_PAPER_ARCHIVE:?}}
checksum=${4:-${GPR_PAPER_SHA256:?}}
revision=${5:-${GPR_PAPER_REVISION:?}}
output="$repro/results/paper-$revision"
mkdir -p "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'status=$?; printf "{\"exit_code\":%s,\"elapsed_seconds\":%s}\n" "$status" "$SECONDS" > "$output/result.json"' EXIT
printf '%s  %s\n' "$checksum" "$archive" | sha256sum --check
python3 - "$archive" "$output" "$checksum" "$revision" <<'PY'
import json, sys, tarfile
from pathlib import Path
archive, output, checksum, revision = sys.argv[1:]
root = Path(output)
source = root / 'source'
source.mkdir(exist_ok=False)
with tarfile.open(archive) as stream:
    stream.extractall(source, filter='data')
(root / 'inputs.json').write_text(json.dumps({
    'archive': archive, 'sha256': checksum, 'revision': revision,
}, indent=2) + '\n')
PY
export CONDA_PREFIX="$prefix" PATH="$prefix/bin:$PATH"
cd "$output/source"
python3 scripts/gen_lea_si.py
python3 scripts/gen_lea_si_gproptim.py
python3 scripts/validate_lea_si.py
emacs -nl --script scripts/org2tex.el src/rg_main.org src/rg_supplement.org
cd src
tectonic -Z shell-escape --keep-logs rg_main.tex
tectonic -Z shell-escape --keep-logs rg_supplement.tex
python3 - <<'PY'
from pathlib import Path
for name in ('rg_main', 'rg_supplement'):
    log = Path(name + '.log').read_text(errors='replace')
    if 'There were undefined references' in log or 'There were undefined citations' in log:
        raise RuntimeError(f'{name} has unresolved references or citations')
PY
sha256sum rg_main.pdf rg_supplement.pdf > "$output/documents.sha256"
cd "$output/source"
python3 scripts/make_arxiv_tarball.py --build
sha256sum arxiv/arxiv.pdf arxiv/arxiv_submit.tar.gz > "$output/preprint.sha256"
