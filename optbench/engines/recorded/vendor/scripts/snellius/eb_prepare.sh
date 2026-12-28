#!/usr/bin/env bash
# Archive a tagged GPRidge release and render its EasyConfig from the recipe
# generator shipped in that release. Runs on a login node: it reads git
# objects and writes deterministic files, and compiles nothing.
#
# Usage: eb_prepare.sh SOURCE_DIR TAG BACKEND [CUDA] [UMA]
#   TAG: release tag, e.g. v1.1.1
#   BACKEND: eigen | scalapack | kokkos | cusolver
#   CUDA: toolkit version (e.g. 13.3.0) for kokkos / cusolver
#   UMA: torch variant for UMA oracle (cpu | pytorch)
set -euo pipefail
src=$(readlink -e "${1:?source checkout}")
tag=${2:?release tag, e.g. v1.1.1}
backend=${3:?backend}
cuda=${4:-}
uma=${5:-}
root=${GPR_SCALING_ROOT:-/scratch-shared/rohitg/2026-11-gpridge-submission/scaling}
version=${tag#v}
eb=$root/eb/$tag
mkdir -p "$eb"
archive=$eb/gpridge-$tag.tar.gz
if [ ! -f "$archive" ]; then
    tmp="$archive.tmp"
    git -C "$src" archive --format=tar --prefix="gpridge-$tag/" "$tag" | gzip -n > "$tmp"
    mv "$tmp" "$archive"
fi
python3 - "$src" "$eb" "$tag" "$archive" "$backend" "$cuda" "$uma" <<'PY'
import subprocess
import sys
from pathlib import Path

src, eb, tag, archive, backend, cuda, uma = sys.argv[1:]
version = tag.lstrip("v")
gen = Path(src) / "easybuild" / "generate_easyconfig.py"
suffix = f"-{backend}"
if cuda:
    suffix += f"-CUDA-{cuda}"
if uma:
    suffix += "-uma"
name = f"GPRidge-{version}-foss-2026.1{suffix}.eb"
target = Path(eb) / name
cmd = [
    sys.executable, str(gen),
    "--tag", tag, "--archive", archive, "--repo", src,
    "--backend", backend, "--output", str(target),
]
if cuda:
    cmd += ["--cuda", cuda]
if uma:
    cmd += ["--uma", uma]
subprocess.run(cmd, check=True)
benches = {
    "scalapack": ["bench_distributed_gp", "bench_dense_backend"],
    "eigen": ["bench_dense_backend"],
    "kokkos": ["bench_dense_backend", "bench_molecular_posterior"],
    "cusolver": ["bench_dense_backend"],
}[backend]
text = target.read_text(encoding="utf-8")
text += (
    f"\n# Copy {tag} release benchmark binaries beside the installation.\n"
    "postinstallcmds = ['mkdir -p %(installdir)s/libexec/gpridge'] + [\n"
    "    'find %(builddir)s -type f -name ' + bench_name + "
    "' -exec cp {} %(installdir)s/libexec/gpridge/ \\\\;'\n"
    f"    for bench_name in {benches!r}\n"
    "] + ['test -x %(installdir)s/libexec/gpridge/' + bench_name "
    f"for bench_name in {benches!r}]\n"
)
target.write_text(text, encoding="utf-8")
print(target)
PY
