#!/usr/bin/env bash
# SPDX-License-Identifier: MIT
# Public search libraries inherit the production oracle's Python and Torch.
set -euo pipefail
prefix=${GPR_ENV_PREFIX:?Set GPR_ENV_PREFIX to the production runtime prefix}
root=${PUBLIC_GP_ROOT:?Set PUBLIC_GP_ROOT to the baseline installation directory}
venv=${PUBLIC_GP_VENV:-$root/venv-native}
scripts=$(cd "$(dirname "$0")" && pwd)
export PATH="$prefix/bin:$HOME/.local/bin:$PATH"
export LD_LIBRARY_PATH="$prefix/lib:${LD_LIBRARY_PATH:-}"
export CC="$prefix/bin/x86_64-conda-linux-gnu-cc"
export CXX="$prefix/bin/x86_64-conda-linux-gnu-c++"
export MPICC="$prefix/bin/mpicc"
export MPICXX="$prefix/bin/mpicxx"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$root/src" "$root/build/sources" "$root/build/wheels"
if [[ ! -x "$venv/bin/python" ]]; then
    "$prefix/bin/python" -m venv --system-site-packages "$venv"
fi
py="$venv/bin/python"
"$py" - "$prefix" <<'PY'
import sys
from pathlib import Path
assert Path(sys.base_prefix).resolve() == Path(sys.argv[1]).resolve(), sys.base_prefix
PY
"$prefix/bin/python" -m pip list --format=freeze > "$root/production-constraints.txt"
"$py" -m pip install --only-binary=:all: -c "$root/production-constraints.txt" \
    'hpfitter==5.0.0' 'scikit-learn==1.8.0' 'pandas==3.0.6' \
    'joblib==1.6.0' 'cffi==2.1.1' 'mpi4py==4.1.2' 'pyxtal==1.1.5'

install_source() {
    local name=$1 url=$2 revision=$3
    local repo="$root/src/$name" source="$root/build/sources/$name"
    if [[ ! -d "$repo/.git" ]]; then
        git clone --no-checkout "$url" "$repo"
    fi
    if ! git -C "$repo" cat-file -e "$revision^{commit}"; then
        git -C "$repo" fetch --depth 1 origin "$revision"
    fi
    if [[ -e "$source/.source-revision" ]]; then
        [[ $(cat "$source/.source-revision") == "$revision" ]]
    else
        mkdir -p "$source"
        git -C "$repo" archive "$revision" | tar -xf - -C "$source"
        printf '%s\n' "$revision" > "$source/.source-revision"
    fi
    if [[ "$name" == CatLearn ]]; then
        "$py" - "$scripts" "$source" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from public_gp_runtime import ensure_catlearn_scalar_indices
ensure_catlearn_scalar_indices(Path(sys.argv[2]))
PY
    elif [[ "$name" == aidts-gpmin ]]; then
        "$py" - "$source/setup.py" <<'PYAID'
import sys
from pathlib import Path
path = Path(sys.argv[1])
text = path.read_text()
old_import = "from setuptools import setup, find_packages"
new_import = "from setuptools import setup, find_namespace_packages"
old_call = "packages=find_packages(),"
new_call = "packages=find_namespace_packages(include=['aidtsgpmin*']),"
if old_import in text and old_call in text:
    text = text.replace(old_import, new_import).replace(old_call, new_call)
else:
    assert new_import in text and new_call in text
path.write_text(text)
PYAID
    elif [[ "$name" == GPR_calculator ]]; then
        "$py" - "$source/setup.py" <<'PY'
import sys
from pathlib import Path
path = Path(sys.argv[1])
text = path.read_text()
text = text.replace("os.environ['CC'] = 'g++'", "os.environ.setdefault('CC', 'g++')")
path.write_text(text)
PY
    fi
    CC="$CXX" "$py" -m pip wheel --no-deps --no-build-isolation \
        --wheel-dir "$root/build/wheels" "$source" > "$root/install-$name.log" 2>&1 || {
        tail -60 "$root/install-$name.log" >&2
        return 1
    }
}
install_source CatLearn https://github.com/SUNCAT-Center/CatLearn.git 6a307f32dbef18da9cd848f632d082b8e4f117b1
install_source aenet-gpr https://github.com/atomisticnet/aenet-gpr.git 093018d9ee5db9dd4e00bf76f97b50fee9b226e4
install_source aidts-gpmin https://gitlab.com/gpatom/aidts-gpmin.git 65a9a19836f058ca64932596fa5d9fd9b596e9fe
install_source GPR_calculator https://github.com/MaterSim/GPR_calculator.git c4d63271a6e87a14171ed43fe85a56b38ee1bea1
"$py" -m pip install --force-reinstall --no-deps "$root"/build/wheels/*.whl
"$py" - "$prefix" "$root" <<'PY'
import hashlib
import importlib.metadata as metadata
import importlib.util
import json
import sys
from pathlib import Path
prefix, root = map(Path, sys.argv[1:])
torch = Path(importlib.util.find_spec('torch').origin).resolve()
assert torch.is_relative_to(prefix.resolve()), torch
sources = {}
for source in sorted((root / 'build/sources').iterdir()):
    sources[source.name] = {
        'revision': (source / '.source-revision').read_text().strip(),
        'sha256': {
            str(path.relative_to(source)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in sorted(source.rglob('*.py'))
            if 'build' not in path.relative_to(source).parts
        },
    }
record = {'python': sys.version, 'base_prefix': str(prefix.resolve()),
          'torch_version': metadata.version('torch'), 'torch_path': str(torch),
          'sources': sources}
(root / 'environment.json').write_text(json.dumps(record, indent=2) + '\n')
PY
"$py" -m pip list --format=freeze > "$root/requirements-freeze.txt"
printf 'Installed public baselines at %s\n' "$venv"
