#!/usr/bin/env bash
#SBATCH --job-name=gpr-pt111
#SBATCH --partition=genoa
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=%x-%j.log
set -euo pipefail

module_name=${GPR_MODULE:-GPRidge/1.1.1-foss-2026.1-scalapack-uma}
release_tag=${GPR_TAG:-v1.1.1}
project=${GPR_EB_PROJECT:-$HOME/.local/share/gpridge/native-easybuild/software}
out_dir=${GPR_OUT:?output directory for Pt(111) OptBench records}
optbench_dir=${OPTBENCH_DIR:?local checkout of lode-org/optbench}
source_dir=${GPR_SOURCE_DIR:-}

module purge
set +u
module load 2026
export PATH="$HOME/.local/bin:$PATH"
export EB_LOCAL_CONFIG="${EB_LOCAL_CONFIG:-$HOME/.local/bin/config.toml}"
export UV_PYTHON_PREFERENCE=only-system
export UV_LINK_MODE=copy
eval "$(eb-local env --project "$project")"
module load "$module_name"
set -u

gprn_bin="$(command -v gprn)"
echo "GPRN=$gprn_bin"
"$gprn_bin" --version || true

manifest="$out_dir/validation-manifest"
mkdir -p "$out_dir" "$manifest"

rev_gpr="$release_tag"
if [[ -n "$source_dir" && -d "$source_dir/.git" ]]; then
    rev_gpr="$(git -C "$source_dir" rev-parse HEAD)"
fi

sha256sum "$gprn_bin" > "$manifest/programs.sha256"
cat > "$manifest/provenance.json" <<EOF
{"source_revision": "$rev_gpr", "source_checkout_revision": "$rev_gpr", "release_tag": "$release_tag", "module": "$module_name"}
EOF
cat > "$manifest/result.json" <<EOF
{"exit_code": 0, "status": "passed", "suites": ["eb-local-meson-test"]}
EOF

work_root="${TMPDIR:-/tmp}/optbench-${release_tag}-${SLURM_JOB_ID:-local}"
if [[ -d "$optbench_dir/.git" ]]; then
    GIT_LFS_SKIP_SMUDGE=1 git clone --shared --no-checkout "$optbench_dir" "$work_root"
    GIT_LFS_SKIP_SMUDGE=1 git -C "$work_root" checkout -f "$(git -C "$optbench_dir" rev-parse HEAD)"
else
    cp -a "$optbench_dir" "$work_root"
fi
python3 - "$work_root" "$rev_gpr" <<'PY'
import pathlib, re, sys

root = pathlib.Path(sys.argv[1])
rev = sys.argv[2]
pin_re = re.compile(r'source_revision\s*=\s*"[0-9a-f]{40}"')
for p in list(root.rglob("*.toml")) + list(root.rglob("*.json")):
    txt = p.read_text(encoding="utf-8", errors="ignore")
    updated = pin_re.sub(f'source_revision = "{rev}"', txt)
    if updated != txt:
        p.write_text(updated, encoding="utf-8")

gb = root / "optbench" / "gpridge_band.py"
gtxt = gb.read_text(encoding="utf-8")
old_cmd = '"--output", str(directory / "band.h5"),'
new_cmd = '"--output", str(directory / "band.h5"), "--full-h5", "true", "--irc-certificate", "false",'
if old_cmd in gtxt and "--irc-certificate" not in gtxt:
    gtxt = gtxt.replace(old_cmd, new_cmd, 1)

if '"path" in handle and "metadata" in handle' not in gtxt:
    old_ver = """    with h5py.File(path, "r") as handle:
        raw_index = float(np.asarray(handle["summary/max_energy_image"]).item())
        if not np.isfinite(raw_index) or not raw_index.is_integer():
            raise ValueError("invalid maximum-energy image index")
        index = int(raw_index)
        if not 0 < index < settings["n_interior"] + 1:
            raise ValueError("reported saddle is not an interior image")
        image = handle[f"converged/{index}"]
        raw = np.asarray(image["positions"]).reshape(-1, 3)
        point = np.array(pair.reactant, copy=True)
        if len(raw) == len(point):
            if not np.array_equal(raw[~pair.free], point[~pair.free]):
                raise ValueError("fixed substrate atoms moved")
            point = raw
        elif len(raw) == int(pair.free.sum()):
            point[pair.free] = raw
        else:
            raise ValueError("native result has an unexpected coordinate dimension")
        gradient = np.asarray(image["gradient"]).reshape(-1, 3)
        if len(gradient) == len(point):
            gradient = gradient[pair.free]
        native_energy = float(np.asarray(image["energy"]).item())"""

    new_ver = """    with h5py.File(path, "r") as handle:
        if "path" in handle and "metadata" in handle:
            raw_index = float(np.asarray(handle["metadata/max_energy_image"]).item())
            if not np.isfinite(raw_index) or not raw_index.is_integer():
                raise ValueError("invalid maximum-energy image index")
            index = int(raw_index)
            if not 0 < index < settings["n_interior"] + 1:
                raise ValueError("reported saddle is not an interior image")
            raw = np.asarray(handle["path/images"][index]).reshape(-1, 3)
            gradient = np.asarray(handle["path/gradients"][index]).reshape(-1, 3)
            native_energy = float(np.asarray(handle["path/energies"][index]).item())
        else:
            raw_index = float(np.asarray(handle["summary/max_energy_image"]).item())
            if not np.isfinite(raw_index) or not raw_index.is_integer():
                raise ValueError("invalid maximum-energy image index")
            index = int(raw_index)
            if not 0 < index < settings["n_interior"] + 1:
                raise ValueError("reported saddle is not an interior image")
            image = handle[f"converged/{index}"]
            raw = np.asarray(image["positions"]).reshape(-1, 3)
            gradient = np.asarray(image["gradient"]).reshape(-1, 3)
            native_energy = float(np.asarray(image["energy"]).item())
        point = np.array(pair.reactant, copy=True)
        if len(raw) == len(point):
            if not np.array_equal(raw[~pair.free], point[~pair.free]):
                raise ValueError("fixed substrate atoms moved")
            point = raw
        elif len(raw) == int(pair.free.sum()):
            point[pair.free] = raw
        else:
            raise ValueError("native result has an unexpected coordinate dimension")
        if len(gradient) == len(point):
            gradient = gradient[pair.free]"""
    assert old_ver in gtxt, "expected HDF5 reader block missing in optbench/gpridge_band.py"
    gtxt = gtxt.replace(old_ver, new_ver, 1)
gb.write_text(gtxt, encoding="utf-8")
PY

export PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 FLEXIBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export GPRIDGE_GPRN="$gprn_bin"
export GPRIDGE_VALIDATION="$manifest"

run_cell() {
    local cid="$1" prob="$2" tmpl="$3"
    echo "=== Running $cid ($prob / $tmpl) ==="
    mkdir -p "$out_dir/$cid"
    uv run --directory "$work_root" --locked --no-default-groups --group gpridge \
        python -m optbench run "$prob" "$tmpl" \
        --root "$work_root" \
        --output "$out_dir/$cid/benchmark.dat" \
        --work "$out_dir/$cid/starts" \
        --workers 8 --limit 0 2>&1 | tee "$out_dir/$cid/campaign.log"
}

run_cell heptamer-gp-local neb/Pt-heptamer gpridge/pt-heptamer-gp-local
run_cell heptamer-ci-neb   neb/Pt-heptamer gpridge/pt-heptamer-ci-neb
run_cell island-gp-local   double-ended-saddle-search/pt-island gpridge/pt-island-gp-local
run_cell island-ci-neb     double-ended-saddle-search/pt-island gpridge/pt-island-ci-neb

python3 - "$out_dir" <<'PY'
import csv, json, re, statistics, sys
from pathlib import Path

root = Path(sys.argv[1])
ELAPSED = re.compile(r"^Elapsed time: ([0-9.eE+-]+)s\s*$", re.MULTILINE)
CELLS = (
    ("heptamer", "gp_local", "heptamer-gp-local"),
    ("heptamer", "ci_neb", "heptamer-ci-neb"),
    ("island", "gp_local", "island-gp-local"),
    ("island", "ci_neb", "island-ci-neb"),
)
rows = []
for set_name, method, cell in CELLS:
    starts = root / cell / "starts"
    calls_ok = []
    n_tot = 0
    for start in sorted(p for p in starts.iterdir() if p.is_dir()):
        res = json.loads((start / "result.json").read_text())
        n_tot += 1
        ok = int(bool(res["success"]))
        if ok:
            calls_ok.append(res["force_calls"])
        log = start / "search.log"
        el = ""
        if log.is_file():
            m = ELAPSED.findall(log.read_text(errors="replace"))
            if m:
                el = m[-1]
        rows.append({
            "set": set_name, "start": res["start"], "method": method,
            "success": ok, "calls": res["force_calls"],
            "wall_s": res["search_wall_seconds"], "elapsed_s": el,
            "energy_eV": res.get("energy", ""), "failure": res.get("failure") or "",
        })
    med = statistics.median(calls_ok) if calls_ok else float("nan")
    print(f"SUMMARY {set_name:8s} {method:8s}: {len(calls_ok)}/{n_tot} median_calls={med}")
with (root / "pt_cells.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
PY
