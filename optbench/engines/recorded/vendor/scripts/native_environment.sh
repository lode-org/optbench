#!/usr/bin/env bash
# Shared toolchain and runtime environment for native builds and campaigns.
prefix=${GPR_ENV_PREFIX:?Set GPR_ENV_PREFIX}
# The controller environment carries build tools absent from a runtime prefix.
gpr_build_tools_prefix=${GPR_BINDGEN_PREFIX:-${CONDA_PREFIX:-}}
export CONDA_PREFIX="$prefix"
export PATH="$prefix/bin:$HOME/.pixi/bin:$HOME/.cargo/bin:$HOME/.local/bin:/usr/bin:$PATH"
export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
# Communication modules follow the packaged runtime, then the pinned prefix.
for gpr_transport_root in "${GPR_BUILD_DIR:-}" "$prefix"; do
    [[ -n "$gpr_transport_root" && -d "$gpr_transport_root" ]] || continue
    gpr_transport_root=$(CDPATH='' cd -- "$gpr_transport_root" >/dev/null && pwd -P)
    if [[ ! -v UCX_MODULE_DIR && -d "$gpr_transport_root/lib/ucx" ]]; then
        export UCX_MODULE_DIR="$gpr_transport_root/lib/ucx"
    fi
    if [[ ! -v IBV_DRIVERS && ! -v RDMAV_DRIVERS ]]; then
        gpr_verbs_drivers=
        for gpr_verbs_provider in "$gpr_transport_root"/lib/libibverbs/lib*-rdmav*.so; do
            [[ -f "$gpr_verbs_provider" ]] || continue
            # libibverbs appends its provider ABI suffix to an absolute stem.
            gpr_verbs_stem=${gpr_verbs_provider%-rdmav*.so}
            gpr_verbs_drivers="${gpr_verbs_drivers:+$gpr_verbs_drivers:}$gpr_verbs_stem"
        done
        if [[ -n "$gpr_verbs_drivers" ]]; then
            export IBV_DRIVERS="$gpr_verbs_drivers"
        fi
    fi
done
unset gpr_transport_root gpr_verbs_drivers gpr_verbs_provider gpr_verbs_stem
export PKG_CONFIG_PATH="$prefix/lib/pkgconfig:$prefix/share/pkgconfig"
export CC="$prefix/bin/x86_64-conda-linux-gnu-cc"
export CXX="$prefix/bin/x86_64-conda-linux-gnu-c++"
export FC="$prefix/bin/x86_64-conda-linux-gnu-gfortran"
export CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER="$CC"

# Prefer the runtime prefix's libclang, then the pinned controller environment.
# Bindgen needs the C compiler's headers even when the compute image has none.
if [[ -z "${LIBCLANG_PATH:-}" ]]; then
    gpr_clang_dirs=("$prefix/lib")
    if [[ -n "$gpr_build_tools_prefix" ]]; then
        gpr_clang_dirs+=("$gpr_build_tools_prefix/lib")
    fi
    for gpr_clang_dir in "${gpr_clang_dirs[@]}"; do
        for gpr_clang_library in "$gpr_clang_dir"/libclang.so* "$gpr_clang_dir"/libclang-*.so*; do
            if [[ -f "$gpr_clang_library" ]]; then
                export LIBCLANG_PATH="$gpr_clang_dir"
                break 2
            fi
        done
    done
fi
if [[ -n "${LIBCLANG_PATH:-}" && -x "$CC" ]]; then
    gpr_bindgen_sysroot=$("$CC" -print-sysroot)
    gpr_bindgen_headers=$("$CC" -print-file-name=include)
    export BINDGEN_EXTRA_CLANG_ARGS="--sysroot=\"$gpr_bindgen_sysroot\" -isystem \"$gpr_bindgen_headers\"${BINDGEN_EXTRA_CLANG_ARGS:+ $BINDGEN_EXTRA_CLANG_ARGS}"
fi
unset gpr_build_tools_prefix gpr_clang_dirs gpr_clang_dir gpr_clang_library
unset gpr_bindgen_sysroot gpr_bindgen_headers
# The Conda GCC driver selects its bundled GNU linker.
export CARGO_ENCODED_RUSTFLAGS="-Clink-arg=-fuse-ld=bfd"
export CARGO_BUILD_JOBS=${SLURM_CPUS_PER_TASK:-4}
export CMAKE_BUILD_PARALLEL_LEVEL=${SLURM_CPUS_PER_TASK:-4}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
purelib=$(python -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
export LD_LIBRARY_PATH="$purelib/torch/lib:$LD_LIBRARY_PATH"
# The Torch bindings select a library built for the installed major.minor ABI.
# Distribution metadata locates it without loading the Torch runtime.
torch_abi=$(python - <<'PYABI'
from importlib.metadata import PackageNotFoundError, version
try:
    print(".".join(version("torch").split(".")[:2]))
except PackageNotFoundError:
    pass
PYABI
)
if [[ -n "$torch_abi" ]]; then
    for native_library_dir in \
        "$purelib/metatensor/lib" \
        "$purelib/metatomic/torch/torch-$torch_abi/lib" \
        "$purelib/metatensor/torch/torch-$torch_abi/lib" \
        "$purelib/metatensor_torch/torch-$torch_abi/lib"; do
        if [[ -d "$native_library_dir" ]]; then
            export LD_LIBRARY_PATH="$native_library_dir:$LD_LIBRARY_PATH"
        fi
    done
fi
export CMAKE_PREFIX_PATH="$purelib/metatensor:$purelib/torch/share/cmake:$prefix:${CMAKE_PREFIX_PATH:-}"

# Native SOAP descriptors use a pinned C ABI outside the oracle environment.
if [[ -n "${GPR_REPRO_ROOT:-}" && -x "$GPR_REPRO_ROOT/.venvs/native-descriptors/bin/python" ]]; then
    descriptor_packages=$("$GPR_REPRO_ROOT/.venvs/native-descriptors/bin/python" -c 'import sysconfig; print(sysconfig.get_paths()["purelib"])')
    export CMAKE_PREFIX_PATH="$descriptor_packages/featomic:$descriptor_packages/metatensor:$CMAKE_PREFIX_PATH"
fi
