#!/usr/bin/env bash
# Build gprd and gprn of a GPRidge source tree in the configuration of its
# pixi build task: the activated pixi environment, the Torch native file and
# the task's meson options, in a build directory outside the source tree.
#
# usage: revision_build.sh SOURCE BUILD ENV_PREFIX PIXI CARGO_HOME OPTIONS JOBS
#
# ENV_PREFIX is an installed pixi environment (<project>/.pixi/envs/<name>);
# OPTIONS is a file with one meson option per line, read from the task of the
# source revision by scripts/revision_campaign.py. The caller starts this
# script from an empty environment, so only the activation decides what the
# compiler sees.
set -euo pipefail
source_root=$1 build=$2 prefix=$3 pixi=$4 cargo_home=$5 options_file=$6 jobs=$7

project=$(realpath "$prefix/../../..")
environment=$(basename "$prefix")
[[ -f $project/pixi.toml ]] || { echo "no pixi project owns $prefix" >&2; exit 2; }
# Activation scripts read unset variables and return nonzero freely.
set +eu
eval "$("$pixi" shell-hook --manifest-path "$project/pixi.toml" \
    --environment "$environment" --as-is --shell bash)"
set -eu
[[ ${CONDA_PREFIX:-} == "$prefix" ]] || { echo "activation did not select $prefix" >&2; exit 2; }

export LD_LIBRARY_PATH="$prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
source "$(dirname "${BASH_SOURCE[0]}")/revision_rust.sh" "$cargo_home"
mkdir -p "$(dirname "$build")"

cd "$source_root"
echo "=== source $(git rev-parse HEAD)"
echo "=== $(rustc --version)"
native="$(dirname "$build")/scalapack-native.ini"
python scripts/write_torch_native_file.py --require-metatomic "$native"
torch_cmake=$(python -c "import torch; print(torch.utils.cmake_prefix_path)")
export CMAKE_PREFIX_PATH="$torch_cmake:${CMAKE_PREFIX_PATH:-}"
export PKG_CONFIG_PATH="$prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:${PKG_CONFIG_PATH}}"
vesin_lib=$(python -c "import vesin, pathlib; print(pathlib.Path(vesin.__file__).resolve().parent / 'lib')")
export LIBRARY_PATH="${vesin_lib}${LIBRARY_PATH:+:${LIBRARY_PATH}}"
export LD_LIBRARY_PATH="${vesin_lib}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"

mapfile -t options < "$options_file"
echo "=== options ${options[*]}"
setup=(meson setup)
if [[ -d $build/meson-private ]]; then
    setup+=(--reconfigure)
fi
"${setup[@]}" "$build" --buildtype release --native-file "$native" "${options[@]}"
# librgpot opens its neighbour-search libraries at run time from its own
# directory, and the drivers of GPRidge 1.1.0 to 1.5.5 do not build them.
targets=(gprd gprn)
if grep -qs '^build liblinkcell\.so ' "$build/build.ninja"; then
    targets+=(liblinkcell.so)
fi
ninja -C "$build" -j "$jobs" "${targets[@]}"
echo "=== build done"
