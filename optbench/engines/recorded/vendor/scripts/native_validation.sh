#!/usr/bin/env bash
# Shared provenance and exit accounting for native validation jobs.
set -euo pipefail
repro=${GPR_REPRO_ROOT:?Set GPR_REPRO_ROOT}
source_root=${GPR_SOURCE_ROOT:?Set GPR_SOURCE_ROOT}
validation_id=${SLURM_JOB_ID:-${GPR_VALIDATION_ID:?Set GPR_VALIDATION_ID for direct remote validation}}
export GPR_VALIDATION_ID="$validation_id"
source "$repro/scripts/native_environment.sh"
# The suites of a revision campaign link the library its build made, so they
# are built with the Rust toolchain of that build.
if [[ -n ${GPR_REVISION_CARGO_HOME:-} ]]; then
    source "$repro/scripts/revision_rust.sh" "$GPR_REVISION_CARGO_HOME"
fi

native_validation_begin() {
    validation_kind=$1
    shift
    local gpr_source_lock_mode=exclusive
    if [[ -z ${GPR_SOURCE_ARCHIVE:-} ]] && {
        [[ "$validation_kind" == fit-replay ]] ||
        [[ "$validation_kind" == python && ${GPR_BUILD_PYTHON_BINDINGS:-false} != true ]];
    }; then
        gpr_source_lock_mode=shared
    fi
    source "$repro/scripts/native_source_lock.sh"
    # GPR_VALIDATION_DIR places the manifest of a campaign under its own root.
    output=${GPR_VALIDATION_DIR:-"$repro/results/native-validation/$validation_kind-$GPR_VALIDATION_ID"}
    mkdir -p "$output"
    export GPR_VALIDATION_OUTPUT="$output"
    python - "$source_root" "$repro" "$validation_kind" "$@" <<'PYMETA'
import hashlib, json, os, subprocess, sys, time
from pathlib import Path
source, repro, kind, *arguments = sys.argv[1:]
def revision(directory):
    result = subprocess.run(['git', '-C', directory, 'rev-parse', 'HEAD'], text=True, capture_output=True)
    return result.stdout.strip() if result.returncode == 0 else None
archive = os.environ.get('GPR_SOURCE_ARCHIVE')
validator_files = ['native_validation.sh', 'native_source_lock.sh', 'native_environment.sh', 'stage_native_source.sh', 'stage_native_source.py']
validator_files += {'molecular-frame': ['validate_molecular_frame_terra.sbatch'],
                    'aoti-publication': ['validate_aoti_publication_terra.sbatch'],
                    'anchor-handoff': ['benchmark_anchor_handoff_terra.sbatch', '../analysis/mpi/benchmark_anchor_handoff.cpp', 'build_basis_benchmark.py'],
                    'rgmin': ['validate_rgmin_terra.sbatch'],
                    'gpr': ['validate_native_terra.sbatch', 'native_ninja.sh'],
                    'cmake': ['validate_native_cmake.sbatch'],
                    'refit-order': ['validate_refit_posterior.sbatch', '../analysis/verify_refit_posterior.py'],
                    'band-replay': ['replay_native_band.py', 'replay_native_band_terra.sbatch'],
                    'distributed-gp': ['benchmark_distributed_gp.py', 'benchmark_distributed_gp.sbatch', '../umaRuns/workflow/scripts/native_launch.py'],
                    'fit-replay': ['replay_native_fit.py', 'replay_native_fit_terra.sbatch', '../umaRuns/workflow/scripts/native_launch.py'],
                    'contact-domain': ['validate_contact_domain.sbatch', 'recreate_native_build.py', '../analysis/verify_contact_domain.py'],
                    'covariance': ['validate_covariance_precision_terra.sbatch'],
                    'force-support': ['audit_force_support_terra.sbatch', '../analysis/audit_force_support.py'],
                    'final-curvature': ['audit_final_curvature_terra.sbatch', '../analysis/audit_final_dimer_curvature.py', '../analysis/audit_force_support.py'],
                    'symbolic': ['validate_symbolic_terra.sbatch'],
                    'python': ['validate_python_terra.sbatch', 'build_python_validation.py'],
                    'kernel-evidence': ['compare_kernels_terra.sbatch'],
                    'escape-likelihood': ['audit_escape_likelihood_terra.sbatch'],
                    'oracle-symmetry': ['audit_uma_planar_terra.sbatch', '../analysis/audit_uma_planar_force.py'],
                    'reference': ['audit_reference_terra.sbatch'],
                    'soft-saddle': ['audit_soft_saddle_terra.sbatch', '../analysis/audit_soft_saddle.py', '../analysis/replay_observation_archive.py'],
                    'reference-refine': ['refine_reference_terra.sbatch', '../analysis/refine_native_reference.py'],
                    'debugger': ['trace_native_exception_terra.sbatch'],
                    'refit-trace': ['trace_mode_refit_terra.sbatch', '../analysis/trace_mode_refit.gdb'],
                    'krylov': ['validate_libkrylov_terra.sbatch'],
                    'kappa-operator': ['build_kappa_capture_terra.sbatch', '../analysis/capture_kappa_operator.cpp'],
                    'rgsaddle': ['validate_rgsaddle_terra.sbatch'],
                    'rust': ['validate_rust_terra.sbatch'],
                    'mpi-basis': ['benchmark_basis_terra.sbatch', 'build_basis_benchmark.py'],
                    'anchor-factor': ['benchmark_anchor_factor.sbatch', 'build_basis_benchmark.py', '../analysis/mpi/benchmark_anchor_factor.cpp'],
                    'chart-kernel': ['benchmark_chart_kernel.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_chart_kernel.cpp'],
                    'conditional-gradient': ['benchmark_conditional_gradient.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_conditional_gradient.cpp'],
                    'molecular-hessian': ['audit_molecular_gp_hessian.sbatch', 'build_basis_benchmark.py', '../analysis/audit_molecular_gp_hessian.cpp', '../analysis/fixtures/hydro_pair_covariance.txt', '../analysis/fixtures/hydro_transverse_curvature.txt', '../analysis/fixtures/hydro_transverse_curvature.json', '../analysis/fixtures/hydro_transverse_curvature.params'],
                    'active-covariance': ['benchmark_active_covariance.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_active_covariance.cpp', '../analysis/fixtures/hydro_pair_covariance.txt', '../analysis/fixtures/hydro_pair_covariance.json'],
                    'environment-roundoff': ['audit_environment_mean.sbatch', 'build_basis_benchmark.py', '../analysis/audit_environment_mean.cpp'],
                    'environment-mean': ['benchmark_environment_mean.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_environment_mean.cpp', '../analysis/verify_environment_mean_product.py'],
                    'fitted-environment-mean': ['benchmark_fitted_environment_mean.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_fitted_environment_mean.cpp', '../analysis/verify_fitted_kernel_mean.py', '../analysis/fixtures/hydro_pair_covariance.txt', '../analysis/fixtures/hydro_pair_covariance.json'],
                    'environment-kernel': ['benchmark_environment_kernel.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_environment_kernel.cpp', '../analysis/verify_environment_contraction.py'],
                    'posterior-fidelity': ['audit_active_posterior_terra.sbatch', 'build_basis_benchmark.py', '../analysis/audit_active_posterior_forces.cpp'],
                    'geometry-loo': ['audit_geometry_loo.sbatch', 'build_basis_benchmark.py', '../analysis/audit_geometry_loo.cpp'],
                    'posterior-functional': ['benchmark_posterior_functional.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_posterior_functional.cpp', '../analysis/fixtures/hydro_pair_covariance.txt', '../analysis/fixtures/hydro_pair_covariance.json'],
                    'joint-covariance': ['benchmark_joint_covariance_terra.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_joint_covariance.cpp'],
                    'covariance-product': ['benchmark_training_covariance_terra.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_training_covariance.cpp'],
                    'environment-fit': ['audit_environment_fit_terra.sbatch', 'build_basis_benchmark.py', '../analysis/audit_environment_fit.cpp'],
                    'conditional-fit': ['benchmark_conditional_fit_terra.sbatch', 'build_basis_benchmark.py', '../analysis/mpi/benchmark_conditional_fit.cpp'],
                    'likelihood-diagonal': ['benchmark_likelihood_diagonal_terra.sbatch', 'build_basis_benchmark.py', '../analysis/benchmark_likelihood_diagonal.cpp'],
                    'calibration-diagonal': ['benchmark_inverse_diagonal_terra.sbatch', 'build_basis_benchmark.py', '../analysis/mpi/benchmark_inverse_diagonal.cpp'],
                    'inverse-access': ['benchmark_inverse_access_terra.sbatch', 'build_basis_benchmark.py', '../analysis/mpi/benchmark_inverse_access.cpp'],
                    'tile-product': ['benchmark_tile_product.sbatch', 'benchmark_tile_product.py', '../analysis/benchmark_tile_product.cpp'],
                    'training-product': ['test_training_product_terra.sbatch', 'capture_native_gpu.py'],
                    'mpi-profiler': ['build_mpip_terra.sbatch']}[kind]
if os.environ.get('GPR_REVISION_CARGO_HOME'):
    validator_files.append('revision_rust.sh')
record = {
    'kind': kind, 'slurm_job_id': os.environ.get('SLURM_JOB_ID'),
    'execution_id': os.environ['GPR_VALIDATION_ID'],
    'source_root': source, 'source_checkout_revision': revision(source),
    'source_revision': os.environ.get('GPR_SOURCE_REVISION'),
    'source_archive_expected_sha256': os.environ.get('GPR_SOURCE_SHA256'),
    'repro_revision': os.environ.get('GPR_REPRO_REVISION') or revision(repro), 'arguments': arguments,
    'requested_openblas': os.environ.get('GPR_USE_OPENBLAS'),
    'refresh_dependencies': os.environ.get('GPR_REFRESH_DEPENDENCIES', 'false'),
    'requested_linalg_backend': os.environ.get('GPR_LINALG_BACKEND'),
    'build_directory': os.environ.get('GPR_BUILD_DIR', 'build-native'),
    'build_debug': os.environ.get('GPR_BUILD_DEBUG', 'false'),
    'compiler_temporary_directory': os.environ.get('TMPDIR'),

    'build_python_bindings': os.environ.get('GPR_BUILD_PYTHON_BINDINGS', 'false'),
    'environment_prefix': os.environ['GPR_ENV_PREFIX'],
    'revision_cargo_home': os.environ.get('GPR_REVISION_CARGO_HOME'),
    'kappa_dimer_beta': os.environ.get('GPR_TEST_KAPPA_DIMER_BETA'),
    'rgsaddle_library': os.environ.get('RGSADDLE_LIBRARY'),
    'rgsaddle_library_sha256': (hashlib.sha256(Path(os.environ['RGSADDLE_LIBRARY']).read_bytes()).hexdigest()
                               if os.environ.get('RGSADDLE_LIBRARY') else None),
    'started_at': time.time(),
    'validator_files_sha256': {name: hashlib.sha256(Path(repro, 'scripts', name).read_bytes()).hexdigest()
                               for name in validator_files},
}
if archive:
    path = Path(archive)
    record['source_archive'] = str(path)
    record['source_archive_sha256'] = hashlib.file_digest(path.open('rb'), 'sha256').hexdigest()
    sys.path.insert(0, str(Path(repro, 'scripts')))
    from stage_native_source import archive_provenance
    source_metadata = archive_provenance(path, record['source_revision'])
    record['source_revision'] = source_metadata.get('source_revision')
    record['source_provenance'] = source_metadata
Path(os.environ['GPR_VALIDATION_OUTPUT'], 'provenance.json').write_text(json.dumps(record, indent=2)+'\n')
PYMETA
    exec > >(tee -a "$output/run.log") 2>&1
    trap 'native_validation_finish "$?"' EXIT
    trap 'exit 143' TERM
    trap 'exit 130' INT
    trap 'exit 129' HUP
    if [ -n "${GPR_SOURCE_ARCHIVE:-}" ]; then
        if [ -n "${GPR_SOURCE_SHA256:-}" ]; then
            printf '%s  %s\n' "$GPR_SOURCE_SHA256" "$GPR_SOURCE_ARCHIVE" | sha256sum --check
        fi
        local -a source_arguments=()
        if [[ "$validation_kind" == gpr ]]; then
            local staged_build="${GPR_BUILD_DIR:-build-native}"
            if [[ "$staged_build" != /* ]]; then
                staged_build="$source_root/$staged_build"
            fi
            source_arguments+=(--build-state "$staged_build/.gpr-native-source.json")
        fi
        bash "$repro/scripts/stage_native_source.sh" "$GPR_SOURCE_ARCHIVE" "$source_root" "${source_arguments[@]}"
    fi
    if [ "$validation_kind" = python ] || [ "$validation_kind" = mpi-profiler ] || [ "$validation_kind" = symbolic ]; then
        python - "$@" <<'PYINPUT'
import hashlib, json, os, sys
from pathlib import Path
path = Path(os.environ['GPR_VALIDATION_OUTPUT'], 'provenance.json')
record = json.loads(path.read_text())
key = 'proof_files_sha256' if record['kind'] == 'symbolic' else 'input_files_sha256'
inputs = [Path(name) for name in sys.argv[1:]]
if record['kind'] == 'python':
    # Pytest accepts options and node selectors beside input paths.
    source_root = Path(os.environ['GPR_SOURCE_ROOT'])
    inputs = [Path(name.split('::', 1)[0]) for name in sys.argv[1:]]
    inputs = [item if item.is_absolute() else source_root / item for item in inputs]
    expanded_inputs = set()
    for item in inputs:
        if item.is_dir():
            expanded_inputs.update(
                path for path in item.rglob('*')
                if path.is_file()
                and not any(part in {'__pycache__', '.pytest_cache'}
                            for part in path.relative_to(item).parts)
            )
        elif item.is_file():
            expanded_inputs.add(item)
    inputs = sorted(expanded_inputs)
record[key] = {str(item.resolve()): hashlib.sha256(item.read_bytes()).hexdigest()
               for item in inputs}
path.write_text(json.dumps(record, indent=2)+'\n')
PYINPUT
    fi
}

native_validation_finish() {
    validation_status=$1
    trap - EXIT
    python - "$validation_status" <<'PYRESULT'
import json, os, sys, time
from pathlib import Path
output = Path(os.environ['GPR_VALIDATION_OUTPUT'])
record = json.loads((output/'provenance.json').read_text())
result = {'exit_code': int(sys.argv[1]), 'elapsed_seconds': time.time()-record['started_at']}
(output/'result.json').write_text(json.dumps(result, indent=2)+'\n')
PYRESULT
    exit "$validation_status"
}
