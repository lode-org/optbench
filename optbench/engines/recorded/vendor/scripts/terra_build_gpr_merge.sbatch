#!/usr/bin/env bash
#SBATCH --job-name=mrg-gpr-build
#SBATCH --partition=cpu
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=26G
#SBATCH --time=02:00:00
set -uo pipefail
source ~/.cargo/env
export GPR_ENV_PREFIX=$HOME/Git/Github/TheochemUI/gpr_optim/.pixi/envs/scalapack
export GPR_REPRO_ROOT=$HOME/Git/Github/TheochemUI/gpr_optim_repro
export GPR_SOURCE_ROOT=$HOME/wt/gpr_optim/merge
export GPR_BUILD_DIR=build-merge
source "$GPR_REPRO_ROOT/scripts/native_environment.sh"
source "$GPR_REPRO_ROOT/scripts/native_source_lock.sh"
cd "$GPR_SOURCE_ROOT"
echo CONFIGURE_RC=0
tail -3 meson.anneal.log
ninja -C "$GPR_BUILD_DIR" -j ${SLURM_CPUS_PER_TASK:-8} gprd gprn tests/test_gpr tests/test_scg ${EXTRA_TARGETS:-} > ninja.anneal.log 2>&1; RC=$?
grep -n "error\b\|error:" ninja.anneal.log | grep -v "Werror\|-Wno-error" | head -30; echo BUILD_RC=$RC
[ $RC = 0 ] || exit "$RC"
nm -D "$GPR_BUILD_DIR/libgpr_optim.so" 2>/dev/null | grep -c "anneal_box_minimize\| eindir_" ; nm "$GPR_BUILD_DIR/gprd" | grep -c " T eindir_"
timeout 1500 "$GPR_BUILD_DIR/tests/test_gpr" --gtest_filter='*AnnealStage*:*SubsetVariance*:*TiedLengthScales*:*Rgmin*' > test_gpr.anneal.log 2>&1; GPR_RC=$?; echo GPR_RC=$GPR_RC
grep -E "^\[  (PASSED|FAILED)|FAILED  \]|Anneal stage" test_gpr.anneal.log | tail -12
timeout 600 "$GPR_BUILD_DIR/tests/test_scg" --gtest_filter="*Rgmin*" > test_scg.anneal.log 2>&1; SCG_RC=$?; echo SCG_RC=$SCG_RC
grep -E "^\[  (PASSED|FAILED)|FAILED  \]" test_scg.anneal.log | tail -6
if (( GPR_RC != 0 )); then exit "$GPR_RC"; fi
exit "$SCG_RC"
