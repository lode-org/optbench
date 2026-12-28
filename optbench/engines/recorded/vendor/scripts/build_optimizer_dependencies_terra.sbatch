#!/usr/bin/env bash
#SBATCH --job-name=gpr-upstream
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
set -euo pipefail
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
saddle_root=${RGSADDLE_SOURCE_ROOT:?Set RGSADDLE_SOURCE_ROOT}
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source "$repro/scripts/native_environment.sh"
mkdir -p "$repro/results/native-build"
cd "$source_root/subprojects/rgmin"
cargo build --locked --features capi
cargo test --locked --features capi
cd "$saddle_root"
cargo build --locked --features capi
cargo test --locked --features capi
cargo build --locked --release --features capi
cargo clippy --locked --features capi -- -D warnings
"$CC" -std=c11 -Wall -Wextra -Werror -I include tests/c/abi_smoke.c \
    -L target/release -lrgsaddle -lm -Wl,-rpath,"$saddle_root/target/release" \
    -o target/abi_smoke
target/abi_smoke
sha256sum target/release/librgsaddle.so > "$repro/results/native-build/rgsaddle-sha256.txt"
