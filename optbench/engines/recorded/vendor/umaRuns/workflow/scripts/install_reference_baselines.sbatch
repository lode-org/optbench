#!/usr/bin/env bash
#SBATCH --job-name=reference-baselines-install
#SBATCH --partition=short
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}/scripts/native_environment.sh"
root=${PUBLIC_GP_ROOT:?Set PUBLIC_GP_ROOT}
mkdir -p "$root"
python -m venv --system-site-packages "$root/venv-native"
py="$root/venv-native/bin/python"
python -m pip list --format=freeze > "$root/production-constraints.txt"
"$py" -m pip install -c "$root/production-constraints.txt" \
  --report "$root/install.json" 'sella==2.6.0' 'mlfsm==1.0.1'
"$py" - "$root" "$GPR_ENV_PREFIX" <<'PY'
import hashlib
import importlib.metadata as metadata
import importlib.util
import json
from pathlib import Path
import sys

root, prefix = map(Path, sys.argv[1:])
assert Path(sys.base_prefix).resolve() == prefix.resolve()
sources = {}
for name, expected in (("sella", "2.6.0"), ("mlfsm", "1.0.1")):
    assert metadata.version(name) == expected
    dist = metadata.distribution(name)
    sources[name] = {
        "revision": "pypi:" + name + "==" + expected,
        "sha256": {
            str(path): hashlib.sha256(Path(dist.locate_file(path)).read_bytes()).hexdigest()
            for path in dist.files if str(path).endswith((".py", ".so"))
        },
    }
torch = Path(importlib.util.find_spec("torch").origin).resolve()
assert torch.is_relative_to(prefix.resolve())
(root / "environment.json").write_text(json.dumps({
    "base_prefix": str(prefix.resolve()), "python": sys.version,
    "torch_version": metadata.version("torch"), "torch_path": str(torch),
    "sources": sources,
    "install_report_sha256": hashlib.sha256((root / "install.json").read_bytes()).hexdigest(),
}, indent=2) + "\n")
from sella import Sella
from mlfsm.cos import FreezingString
from mlfsm.opt import CartesianOptimizer
print("Imports:", Sella.__name__, FreezingString.__name__, CartesianOptimizer.__name__)
PY
"$py" -m pip list --format=freeze > "$root/requirements-freeze.txt"
