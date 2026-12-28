#!/usr/bin/env bash
#SBATCH --job-name=gpr-contact-domain
#SBATCH --partition=any_cpu
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:45:00
set -euo pipefail
source "${GPR_REPRO_ROOT:?}/scripts/native_validation.sh"
native_validation_begin contact-domain "$@"
cd "$source_root"
build=${GPR_BUILD_DIR:-build-native}
sha256sum meson.build main.cpp main_neb.cpp subprojects/rgpot/meson.build subprojects/rgpot/CppCore/meson.build subprojects/rgpot/CppCore/rgpot/UmaPot/meson.build gpr/AtomicDimer.cpp gpr/auxiliary/PairDistanceDomain.h gpr/neb/GPNEB.cpp gpr/neb/GPNEB.h tests/gpr/AtomicDimerTest.cpp tests/gpr/neb/GPNEBCoreTest.cpp tests/gpr/neb/GPNEBSessionTest.cpp > "$output/source-files.sha256"
if [[ ${GPR_RECREATE_BUILD:-false} == true ]]; then
    configuration_args=()
    if [[ -n ${GPR_BUILD_CONFIGURATION:-} ]]; then
        configuration_args=(--configuration "$GPR_BUILD_CONFIGURATION")
    fi
    python "$repro/scripts/recreate_native_build.py" "$build" "$output/build-before-reset" "${configuration_args[@]}"
else
    meson setup --reconfigure "$build"
fi
cp "$build/meson-info/intro-buildoptions.json" "$output/build-options.json"
ninja -C "$build" -j "${GPR_BUILD_JOBS:-${SLURM_CPUS_PER_TASK:-1}}" gprn gprd test_gprd_cli test_gprn_cli tests/test_atomic_dimer tests/test_gpneb
sha256sum --check "$output/source-files.sha256"
sha256sum "$build/gprn" "$build/gprd" "$build/libgpr_optim.so" "$build/test_gprd_cli" "$build/test_gprn_cli" "$build/tests/test_atomic_dimer" "$build/tests/test_gpneb" > "$output/binaries.sha256"
status=0
python "$repro/analysis/verify_contact_domain.py" || status=$?
for program in test_gprd_cli test_gprn_cli tests/test_atomic_dimer tests/test_gpneb; do
    "$build/$program" --gtest_output="json:$output/${program##*/}.json" || status=$?
done
mpirun -n 2 "$build/tests/test_gpneb" --gtest_filter='GPNEBTest.*Contact*:GPNEBTest.RepeatedCompressionRetainsTheEndpointDistanceFloor' || status=$?
mpirun -n 2 "$build/tests/test_atomic_dimer" --gtest_filter='AtomicDimerTest.RefitConsistencyUsesTheActivePosterior:AtomicDimerTest.CurvatureContradictionOverridesConsistentForces' || status=$?
sha256sum --check "$output/source-files.sha256" || status=$?
exit "$status"
