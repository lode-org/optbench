#!/usr/bin/env bash
#SBATCH --job-name=gpr-native
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=04:00:00
set -euo pipefail

repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT to the reproducer checkout}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT to the current source checkout}
prefix=${GPR_ENV_PREFIX:?Set GPR_ENV_PREFIX to the compiled dependency environment}
build=${GPR_BUILD_DIR:-build-native}
descriptor_env="$repro/.venvs/native-descriptors"
source "$repro/scripts/native_source_lock.sh"
source "$repro/scripts/native_environment.sh"
: "${RGSADDLE_LIBRARY:?Set RGSADDLE_LIBRARY to the upstream shared library}"
mkdir -p "$repro/results/native-build" "$repro/.venvs"
if [ ! -x "$descriptor_env/bin/python" ]; then
    python -m venv --system-site-packages "$descriptor_env"
fi
"$descriptor_env/bin/python" -m pip install --only-binary=:all: "featomic==${GPR_FEATOMIC_VERSION:-0.6.5}"
purelib=$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
descriptor_lib=$("$descriptor_env/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
export CMAKE_PREFIX_PATH="$descriptor_lib/featomic:$purelib/metatensor:$purelib/torch/share/cmake:$prefix:${CMAKE_PREFIX_PATH:-}"
native="$repro/results/native-build/native.ini"
cat > "$native" <<EOF
[binaries]
c = '$prefix/bin/x86_64-conda-linux-gnu-cc'
cpp = '$prefix/bin/x86_64-conda-linux-gnu-c++'
fortran = '$prefix/bin/x86_64-conda-linux-gnu-gfortran'
EOF
if [ -n "${GPR_SOURCE_ARCHIVE:-}" ]; then
    bash "$repro/scripts/stage_native_source.sh" "$GPR_SOURCE_ARCHIVE" "$source_root"
fi
cd "$source_root"
setup_args=()
if [ -f "$build/meson-private/coredata.dat" ]; then
    setup_args+=(--reconfigure)
fi
meson setup "${setup_args[@]}" "$build" --native-file "$native" --buildtype release \
    -Dlinalg_backend=scalapack -Duse_mpi=true -Ddeterministic_reductions=true \
    -Duse_hdf5=true -Duse_capnp=true -Duse_readcon=true \
    -Duse_rgpot_metatomic=true -Duse_rgmin=enabled -Dwith_tests=true \
    -Duse_rgpot_uma=true -Drgpot:with_rpc=true -Duse_readcon_db=enabled \
    -Duse_featomic=enabled -Duse_openblas=true
# Setup and incremental verification use the same recorded validation path.
export GPR_BUILD_DIR="$build"
exec bash "$repro/scripts/validate_native_terra.sbatch" "$@"
