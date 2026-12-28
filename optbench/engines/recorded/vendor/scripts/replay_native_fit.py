"""Compare library fits on copied observations using the production gprd setup."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import tomllib

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "umaRuns/workflow/scripts"))
from native_launch import native_command


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def dump(path, value):
    Path(path).write_text(json.dumps(value, indent=2) + "\n")


def option(argv, key):
    return argv[argv.index(key) + 1]


def replace_option(argv, key, value):
    if key in argv:
        index = argv.index(key) + 1
        if index == len(argv) or argv[index].startswith("--"):
            argv.insert(index, str(value))
        else:
            argv[index] = str(value)
    else:
        argv.extend([key, str(value)])


def training_product_path(specification):
    """Return the external library, or no path for an in-process product."""
    if not specification or specification == "scheme2" or specification.startswith("scheme2:"):
        return None
    return Path(specification).resolve(strict=True)



def gp_library_directory(root):
    """Locate the GP library in a build or packaged runtime."""
    for directory in (root, root / 'lib'):
        if (directory / 'libgpr_optim.so').is_file():
            return directory
    raise FileNotFoundError(root / 'libgpr_optim.so')


def readcon_database_library(root):
    """Use the packaged database library or the native executable's dependency."""
    for path in (root / 'lib/libreadcon_db.so', root / 'libreadcon_db.so'):
        if path.is_file():
            return path
    libraries = subprocess.check_output(['ldd', str(root / 'gprd')], text=True)
    matches = [line.split('=>', 1)[1].rsplit(' (', 1)[0].strip()
               for line in libraries.splitlines()
               if line.strip().startswith('libreadcon_db.so =>')]
    if len(matches) != 1 or not Path(matches[0]).is_absolute() or not Path(matches[0]).is_file():
        raise RuntimeError(f'readcon-db did not resolve from {root / "gprd"}: {matches}')
    return Path(matches[0])


def native_input_files(argv):
    """Validate the recorded files before any archive merge or process launch."""
    inputs = {}
    for flag in ("--pos", "--orient", "--config"):
        if flag not in argv:
            continue
        path = Path(option(argv, flag)).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"retained fit input {flag} is not a file: {path}")
        inputs[flag] = {"path": str(path), "sha256": digest(path)}
    return inputs


def merge_archives(library, seed, additions, destination, atomic_numbers, box, observation_limit=None):
    """Use readcon-db to append a copied dimer ledger to copied band training."""
    shutil.copytree(seed, destination)
    donor = destination.parent / "dimer-input"
    shutil.copytree(additions, donor)
    lib = ct.CDLL(str(library))
    dp = ct.POINTER(ct.c_double)
    signatures = {
        "open": [
            ct.c_char_p,
            ct.POINTER(ct.c_uint32),
            ct.c_uint32,
            dp,
            ct.POINTER(ct.c_size_t),
        ],
        "count": [ct.c_size_t, ct.POINTER(ct.c_uint64)],
        "fetch": [ct.c_size_t, ct.c_uint64, dp, dp, ct.c_uint32, dp],
        "append": [ct.c_size_t, dp, dp, ct.c_double],
        "flush": [ct.c_size_t],
        "dropped": [ct.c_size_t, ct.POINTER(ct.c_uint64)],
        "close": [ct.c_size_t],
    }
    for name, arguments in signatures.items():
        function = getattr(lib, "rkrdb_archive_" + name)
        function.argtypes, function.restype = arguments, ct.c_int

    def call(name, *args):
        status = getattr(lib, "rkrdb_archive_" + name)(*args)
        if status != 0:
            raise RuntimeError(f"readcon-db {name} failed: {status}")

    n = len(atomic_numbers)
    z = (ct.c_uint32 * n)(*atomic_numbers)
    cell = (ct.c_double * 3)(box, box, box)
    target_id, donor_id = ct.c_size_t(), ct.c_size_t()
    call("open", os.fsencode(destination), z, n, cell, ct.byref(target_id))
    try:
        call("open", os.fsencode(donor), z, n, cell, ct.byref(donor_id))
        try:
            initial, extra, final, dropped = (ct.c_uint64() for _ in range(4))
            call("count", target_id, ct.byref(initial))
            call("count", donor_id, ct.byref(extra))
            selected = extra.value
            if observation_limit is not None:
                if not initial.value <= observation_limit <= initial.value + extra.value:
                    raise ValueError('requested observations must include the band seed and fit within the retained archive')
                selected = observation_limit - initial.value
            positions, forces = (ct.c_double * (3 * n))(), (ct.c_double * (3 * n))()
            energy = ct.c_double()
            for index in range(selected):
                call("fetch", donor_id, index, positions, forces, n, ct.byref(energy))
                call("append", target_id, positions, forces, energy)
            call("flush", target_id)
            call("count", target_id, ct.byref(final))
            call("dropped", target_id, ct.byref(dropped))
            if final.value != initial.value + selected or dropped.value:
                raise RuntimeError("archive merge did not preserve every observation")
            return {
                "band_rows": initial.value,
                "dimer_rows": selected,
                "total_rows": final.value,
            }
        finally:
            call("close", donor_id)
    finally:
        call("close", target_id)


def fit_identity(report):
    """Check the numerical result and retain invariants of fixed-work fits."""
    if report['returncode'] != 0 or report['optimizer_failed'] or report['oracle_calls'] != 0:
        raise ValueError('retained fit failed or evaluated the oracle')
    if report['observations'] < 1:
        raise ValueError('retained fit has no observations')
    fields = ('fit_kind', 'configured_subset_history', 'full_data_requested',
              'observations', 'initial_log_parameters', 'fitted_log_parameters',
              'training_energy_rmse', 'training_force_component_rmse')
    for key in ('initial_log_parameters', 'fitted_log_parameters'):
        if not report[key] or not all(math.isfinite(value) for value in report[key]):
            raise ValueError('retained fit has invalid parameters')
    for key in ('training_energy_rmse', 'training_force_component_rmse'):
        if not math.isfinite(report[key]):
            raise ValueError('retained fit has invalid prediction errors')
    identity = {key: report[key] for key in fields}
    phases = report['fit_phase_metrics_by_rank']
    if not phases or [row['rank'] for row in phases] != list(range(len(phases))):
        raise ValueError('retained fit is missing rank metrics')
    for key in ('objective_count', 'gradient_count'):
        values = {row[key] for row in phases}
        if len(values) != 1 or next(iter(values)) < 1:
            raise ValueError('retained fit changed the objective work across ranks')
        identity[key] = next(iter(values))
    return identity


def scaling_arguments(command):
    """Compare replay settings independently of the output destination."""
    arguments = list(command[2:])
    index = arguments.index('--output')
    del arguments[index:index + 2]
    return arguments


def validate_reused_files(output, run, args, variants):
    """Check retained reports against their inputs, runtime bytes and settings."""
    inputs = json.loads((output / 'inputs.json').read_text())
    recorded = json.loads((args.case / 'saddle/gprd.argv.json').read_text())
    if recorded != inputs['recorded_argv']:
        raise ValueError('retained native arguments changed')
    files = [(Path(path) / 'observations.rdb/data.mdb', expected)
             for path, expected in inputs['input_sha256'].items()]
    files.extend((Path(item['path']), item['sha256'])
                 for item in inputs['native_input_files'].values())
    files.extend(((output / 'combined-input/observations.rdb/data.mdb', inputs['merged_data_sha256']),
                  (Path(inputs['environment_types']), inputs['environment_types_sha256'])))
    if args.warm_start:
        seed = Path(option(recorded, '--gp-seed-archive'))
        seed = args.case / seed.relative_to(inputs['recorded_case_root'])
        files.append((seed / 'kernel.txt', inputs['seed_kernel_sha256']))
    for variant in variants:
        work = output / variant
        runtime = json.loads((work / 'runtime.json').read_text())
        root = args.build if variant == 'corrected' else args.baseline_runtime
        files.extend(((gp_library_directory(root) / 'libgpr_optim.so', runtime['gp_library_sha256']),
                      (root / 'gprd', runtime['source_program_sha256']),
                      (work / 'gprd', runtime['program_sha256'])))
        product = runtime.get('training_product_library')
        if product:
            files.append((Path(product), runtime['training_product_library_sha256']))
        requested_product = os.environ.get('GPR_TRAINING_PRODUCT_LIB') if variant == 'corrected' else None
        if not requested_product and '--training-product-library' in recorded:
            requested_product = option(recorded, '--training-product-library')
        product_path = training_product_path(requested_product)
        requested_product = str(product_path) if product_path else requested_product
        if requested_product != runtime.get('training_product_specification'):
            raise ValueError('retained training product differs from the request')
        environment = runtime['arithmetic_environment']
        expected = {key: str(run['layout'][2]) for key in
                    ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS')}
        expected['OPENBLAS_CORETYPE'] = os.environ.get('OPENBLAS_CORETYPE')
        if environment != expected:
            raise ValueError('retained arithmetic environment differs from the request')
        report = json.loads((work / 'result.json').read_text())
        fit = json.loads((work / 'fit.json').read_text())
        if any(report.get(key) != value for key, value in fit.items()):
            raise ValueError('retained result differs from the native fit report')
        timer = 'fit_seconds' if variant == 'corrected' else 'baseline_fit_seconds'
        if run.get(timer) != report['fit_seconds']:
            raise ValueError('retained timer differs from the native fit report')
    for path, expected in files:
        if digest(path) != expected:
            raise ValueError(f'retained input or runtime changed: {path}')


def validate_scaling_run(output, run, variants, references, runtime_references):
    """Require identical fixed-work results, inputs and runtime across placements."""
    inputs = json.loads((output / 'inputs.json').read_text())
    inputs = {key: inputs[key] for key in ('input_sha256', 'merged_data_sha256',
                'native_input_files', 'seed_kernel_sha256', 'environment_types_sha256')}
    identities = {}
    limit = run.get('observations')
    for variant in variants:
        report = json.loads((output / variant / 'result.json').read_text())
        identity = json.dumps(fit_identity(report), sort_keys=True)
        if limit is not None and (report['observations'] != limit or not report['full_data_requested']):
            raise ValueError('retained-fit workload differs from the requested full-data observations')
        if len(report['fit_phase_metrics_by_rank']) != run['layout'][1]:
            raise ValueError('fit rank count differs from the requested layout')
        runtime = json.loads((output / variant / 'runtime.json').read_text())
        runtime = {key: runtime[key] for key in ('gp_library_sha256', 'source_program_sha256')}
        runtime_references.setdefault(variant, runtime)
        reference = references.setdefault((limit, variant), (identity, inputs))
        if (identity, inputs) != reference or runtime != runtime_references[variant]:
            raise ValueError(f'retained-fit numerics, inputs, or runtime differ across placements: {variant}')
        identities[variant] = identity
        timer = 'fit_seconds' if variant == 'corrected' else 'baseline_fit_seconds'
        run[timer] = report['fit_seconds']
    if len(variants) == 2:
        run['baseline_matches_candidate'] = identities['baseline'] == identities['corrected']
    run['numerics_validated'] = True


def run_scaling(args, argv):
    """Repeat the standard native replay at the placements in a TOML plan."""
    if not os.environ.get('SLURM_JOB_ID'):
        raise ValueError('fit scaling requires Slurm')
    with args.scaling_plan.open('rb') as stream:
        plan = tomllib.load(stream)
    if plan['repetitions'] < 1 or not plan['layouts']:
        raise ValueError('fit scaling needs repetitions and placements')
    if any(profile not in ('talp', 'perf_stat') for profile in plan.get('profiles', [])):
        raise ValueError('fit scaling profiles must be talp or perf_stat')
    limits = plan.get('observations', [None] * len(plan['layouts']))
    if 'observations' in plan:
        if (len(limits) != len(plan['layouts']) or
                any(type(value) is not int or value < 1 for value in limits)):
            raise ValueError('observation counts must be positive integers paired with placements')
        if not getattr(args, 'full_data', False) or getattr(args, 'band_only', False):
            raise ValueError('varying observations requires --full-data and the retained dimer archive')
    placements = list(zip(plan['layouts'], limits))
    base = list(argv)
    for flag in ('--scaling-plan', '--resume-scaling'):
        if flag in base:
            index = base.index(flag)
            del base[index:index + 2]
    record = {'plan': plan, 'plan_sha256': digest(args.scaling_plan), 'runs': []}
    references = {}
    runtime_references = {}
    variants = ['corrected'] if args.current_only else ['baseline', 'corrected']
    schedule = []
    for repeat in range(plan['repetitions']):
        ordered = placements if repeat % 2 == 0 else list(reversed(placements))
        schedule.extend((f'rep{repeat + 1}', layout, None, limit) for layout, limit in ordered)
    for profile in plan.get('profiles', []):
        schedule.extend((profile, layout, profile, limit) for layout, limit in (placements[0], placements[-1]))
    commands = []
    for label, layout, profile, limit in schedule:
        nodes, ranks, threads = layout
        name = f'n{nodes}-r{ranks}-t{threads}-{label}'
        if limit is not None:
            name = f'o{limit}-' + name
        output = args.output / name
        command = [sys.executable, str(Path(__file__).resolve()), *base]
        for flag, value in (('--output', output), ('--mpi-nodes', nodes),
                            ('--mpi-ranks', ranks), ('--threads-per-rank', threads),
                            ('--mpi-launcher', 'srun')):
            replace_option(command, flag, value)
        if limit is not None:
            replace_option(command, '--observations', limit)
        run = {'name': name, 'layout': layout, 'profile': profile, 'command': command,
               'source_job': os.environ['SLURM_JOB_ID']}
        if limit is not None:
            run['observations'] = limit
        commands.append(run)
    reusable = {}
    resume = getattr(args, 'resume_scaling', None)
    if resume is not None:
        source = json.loads((resume / 'scaling.json').read_text())
        provenance_path = resume.parent / 'provenance.json'
        source_job = (json.loads(provenance_path.read_text()).get('slurm_job_id')
                      if provenance_path.is_file() else None)
        if source['plan'] != plan or source['plan_sha256'] != record['plan_sha256']:
            raise ValueError('retained scaling plan differs from the request')
        requested = {run['name']: run for run in commands}
        if len({run['name'] for run in source['runs']}) != len(source['runs']):
            raise ValueError('retained scaling index has duplicate runs')
        for run in source['runs']:
            expected = requested.get(run['name'])
            if expected is None or any(run.get(key) != expected.get(key)
                    for key in ('layout', 'profile', 'observations')):
                raise ValueError('retained scaling placement differs from the request')
            if scaling_arguments(run['command']) != scaling_arguments(expected['command']):
                raise ValueError('retained replay arguments differ from the request')
            if run.get('numerics_validated') is not True:
                continue
            if run.get('exit_code') != 0:
                raise ValueError('validated retained replay has a failed exit status')
            folder = resume / run['name']
            validate_reused_files(folder, run, args, variants)
            validate_scaling_run(folder, run, variants, references, runtime_references)
            run['source_job'] = run.get('source_job') or source_job
            if run['source_job'] is None:
                raise ValueError('retained replay has no source job attribution')
            reusable[run['name']] = run
        record['resumed_from'] = str(resume.resolve())
        record['resumed_index_sha256'] = digest(resume / 'scaling.json')
    args.output.mkdir(parents=True, exist_ok=False)
    for run in commands:
        name, profile = run['name'], run['profile']
        output = args.output / name
        if name in reusable:
            retained = reusable[name]
            shutil.copytree(resume / name, output)
            shutil.copy2(resume / (name + '.log'), args.output / (name + '.log'))
            run.update({key: value for key, value in retained.items()
                        if key not in ('command', 'reused_from')})
            run['reused_from'] = str((resume / name).resolve())
            run['retained_command'] = retained['command']
            record['runs'].append(run)
            dump(args.output / 'scaling.json', record)
            print(name, 'validated and reused', flush=True)
            continue
        environment = dict(os.environ)
        environment.pop('GPR_NATIVE_PROFILE', None)
        if profile:
            environment['GPR_NATIVE_PROFILE'] = profile
        if profile == 'perf_stat' and 'perf_stat_events' in plan:
            environment['GPR_PERF_STAT_EVENTS'] = plan['perf_stat_events']
        record['runs'].append(run)
        dump(args.output / 'scaling.json', record)
        with (args.output / (name + '.log')).open('w') as stream:
            result = subprocess.run(run['command'], env=environment, stdout=stream, stderr=subprocess.STDOUT)
        run['exit_code'] = result.returncode
        dump(args.output / 'scaling.json', record)
        result.check_returncode()
        validate_scaling_run(output, run, variants, references, runtime_references)
        dump(args.output / 'scaling.json', record)
        print(name, 'validated', flush=True)
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, type=Path)
    parser.add_argument("--data", type=Path, help="benchmark data root for archive element metadata")
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--baseline-runtime", required=True, type=Path,
                        help="reference native build or packaged runtime")
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--warm-start", action="store_true")
    parser.add_argument("--full-data", action="store_true")
    parser.add_argument("--observations", type=int,
                        help="exact number of retained rows, including the complete band seed")
    parser.add_argument("--band-only", action="store_true",
                        help="replay the handoff training set before dimer measurements")
    parser.add_argument("--current-only", action="store_true")
    parser.add_argument("--mpi-ranks", type=int)
    parser.add_argument("--mpi-nodes", type=int, help="nodes used by each Slurm step")
    parser.add_argument("--scaling-plan", type=Path, help="TOML placements and repeats for fixed-work fits")
    parser.add_argument("--resume-scaling", type=Path,
                        help="reuse verified runs from an existing scaling comparison in a new output")
    parser.add_argument("--mpi-cpu-list",
                        help="ordered logical core IDs for Open MPI; requires one thread per rank")
    parser.add_argument("--mpi-launcher", choices=("auto", "srun", "mpirun"),
                        default=os.environ.get("GPR_MPI_LAUNCHER", "auto"),
                        help="native MPI launcher; auto selects srun inside Slurm")
    parser.add_argument("--threads-per-rank", type=int, default=1)
    parser.add_argument("--check-gradient", action="store_true")
    parser.add_argument("--report-level", type=int, choices=range(4),
                        help="native diagnostic verbosity for both replay variants")
    parser.add_argument("--profile-splits", action="store_true",
                        help="record native energy and gradient phase timers for both fits")
    parser.add_argument("--optimizer", help="Native hyperparameter optimizer override")
    parser.add_argument("--linalg-mode", choices=("library", "reproducible"),
                        help="Native arithmetic mode; default retains the recorded search setting")
    parser.add_argument("--seed-noise", choices=["archive", "destination"],
                        help="select the likelihood variance for a warm seed")
    parser.add_argument("--principled-nugget", choices=["true", "false"],
                        help="select scale-aware regularization for retained fits")
    args = parser.parse_args()
    if args.mpi_launcher not in ("auto", "srun", "mpirun"):
        parser.error("GPR_MPI_LAUNCHER must be auto, srun or mpirun")
    if args.observations is not None and (args.observations < 1 or args.band_only):
        parser.error('--observations requires a positive count and the retained dimer archive')
    if args.resume_scaling is not None and args.scaling_plan is None:
        parser.error('--resume-scaling requires --scaling-plan')
    if args.scaling_plan is not None:
        return run_scaling(args, sys.argv[1:])
    if args.mpi_nodes is not None and (not os.environ.get("SLURM_JOB_ID") or
            args.mpi_launcher == "mpirun" or args.mpi_ranks is None or
            not 1 <= args.mpi_nodes <= args.mpi_ranks):
        parser.error("--mpi-nodes requires Slurm and enough MPI ranks")
    training_product = os.environ.get("GPR_TRAINING_PRODUCT_LIB")
    if training_product:
        library = training_product_path(training_product)
        training_product = str(library) if library else training_product
    if args.threads_per_rank < 1 or (args.mpi_ranks is not None and args.mpi_ranks < 1):
        parser.error("rank and thread counts must be positive")
    if args.mpi_cpu_list and (args.mpi_ranks is None or args.threads_per_rank != 1):
        parser.error("--mpi-cpu-list requires --mpi-ranks and --threads-per-rank 1")
    if args.seed_noise is not None and not args.warm_start:
        parser.error("--seed-noise requires --warm-start")
    if shutil.which("patchelf") is None:
        parser.error("patchelf must be available in the native toolchain environment")
    recorded = json.loads((args.case / "saddle/gprd.argv.json").read_text())
    native_index = next(
        (index for index, arg in enumerate(recorded) if Path(arg).name == "gprd"),
        None,
    )
    if native_index is None:
        raise ValueError("recorded search command has no native dimer executable")
    native_argv = recorded[native_index:]
    recorded_case = Path(option(native_argv, "--pos")).parent.parent
    native_argv = [str(args.case / Path(arg).relative_to(recorded_case))
                   if Path(arg).is_absolute() and Path(arg).is_relative_to(recorded_case)
                   else arg for arg in native_argv]
    recorded_inputs = native_input_files(native_argv)
    args.output.mkdir(parents=True, exist_ok=False)
    case_record = json.loads((args.case / "result.json").read_text())
    if args.data is not None:
        types = args.data / case_record["case"]["environment_types"]
    elif "--gp-environment-types" in recorded:
        types = Path(option(recorded, "--gp-environment-types"))
    else:
        parser.error("--data is required when the recorded fit derives its environment types")
    rows = [
        list(map(int, line.split()))
        for line in types.read_text().splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if [row[0] for row in rows] != list(range(len(rows))):
        raise ValueError("environment types must retain canonical atom order")
    seed = Path(option(native_argv, "--gp-seed-archive"))
    seed_kernel = seed / "kernel.txt"
    kernel_sha256 = digest(seed_kernel) if args.warm_start else None
    if (seed / "training").is_dir():
        seed = seed / "training"
    additions = args.case / "saddle/obs-archive"
    database_library = readcon_database_library(args.baseline_runtime)
    source_hashes = {
        str(path): digest(path / "observations.rdb/data.mdb")
        for path in (seed, additions)
    }
    merged = args.output / "combined-input"
    if args.band_only:
        shutil.copytree(seed, merged)
        counts = {"dimer_rows": 0}
    else:
        counts = merge_archives(
            database_library,
            seed,
            additions,
            merged,
            [row[1] for row in rows],
            float(case_record["case"]["box"]),
            args.observations,
        )
    metadata = {
        "recorded_argv": recorded,
        "recorded_case_root": str(recorded_case),
        "native_input_files": recorded_inputs,
        "replay_case_root": str(args.case),
        "input_sha256": source_hashes,
        "merged_data_sha256": digest(merged / "observations.rdb/data.mdb"),
        "readcon_db_sha256": digest(database_library),
        "environment_types": str(types.resolve()),
        "environment_types_sha256": digest(types),
        "counts": counts,
        "comparison": (
            "warm fits from the archived band kernel on retained observations"
            if args.warm_start
            else "cold fits on retained observations"
        ),
        "full_data_requested": args.full_data,
        "band_only": args.band_only,
        "observation_limit": args.observations,
        "seed_kernel_sha256": kernel_sha256,
        "seed_noise_policy": args.seed_noise,
        "principled_nugget": args.principled_nugget,
        "mpi_ranks": args.mpi_ranks,
        "mpi_nodes": args.mpi_nodes,
        "mpi_launcher": args.mpi_launcher,
        "mpi_cpu_list": args.mpi_cpu_list,
        "threads_per_rank": args.threads_per_rank,
        "profiler": os.environ.get("GPR_NATIVE_PROFILE"),
        "perf_ranks": os.environ.get("GPR_PERF_RANKS"),
        "perf_stat_events": os.environ.get("GPR_PERF_STAT_EVENTS"),
        "profile_splits": args.profile_splits,
        "report_level": args.report_level,
        "training_product_library": str(training_product) if training_product else None,
    }
    dump(args.output / "inputs.json", metadata)
    current_libraries = gp_library_directory(args.build)
    baseline_libraries = gp_library_directory(args.baseline_runtime)
    variants = [
        ("baseline", args.baseline_runtime / "gprd", baseline_libraries),
        ("corrected", args.build / "gprd", current_libraries),
    ]
    if args.current_only:
        variants = variants[1:]
    reports = {}
    for name, source_program, library_directory in variants:
        work = args.output / name
        work.mkdir()
        archive = work / "observations"
        shutil.copytree(merged, archive)
        if args.warm_start:
            shutil.copy2(seed_kernel, archive / "kernel.txt")
        program = work / "gprd"
        shutil.copy2(source_program, program)
        rpath = subprocess.check_output(
            ["patchelf", "--print-rpath", str(program)], text=True
        ).strip()
        rpath = rpath.replace("${ORIGIN}", str(source_program.parent.resolve())).replace(
            "$ORIGIN", str(source_program.parent.resolve())
        )
        subprocess.run(
            [
                "patchelf",
                "--set-rpath",
                str(library_directory) + ":" + rpath,
                str(program),
            ],
            check=True,
        )
        environment = dict(os.environ)
        for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
            environment[key] = str(args.threads_per_rank)
        environment["LD_LIBRARY_PATH"] = (
            str(library_directory) + ":" + environment.get("LD_LIBRARY_PATH", "")
        )
        libraries = subprocess.check_output(
            ["ldd", str(program)], env=environment, text=True
        )
        (work / "libraries.txt").write_text(libraries)
        if "not found" in libraries:
            raise RuntimeError(f"{name} has unresolved runtime libraries")
        loaded = [
            line.split("=>", 1)[1].strip().split()[0]
            for line in libraries.splitlines()
            if line.lstrip().startswith("libgpr_optim.so =>")
        ]
        expected = library_directory / "libgpr_optim.so"
        if len(loaded) != 1 or Path(loaded[0]).resolve() != expected.resolve():
            raise RuntimeError(f"{name} resolved a different GP library: {loaded}")
        command = [str(program), *native_argv[1:]]
        # gprd writes mlflow.run.json beside --pos; a copy in this run's work
        # directory keeps the replay from replacing the retained case's record.
        staged_pos = work / "pos.con"
        shutil.copyfile(option(command, "--pos"), staged_pos)
        replace_option(command, "--pos", staged_pos)
        replace_option(command, "--linalg-threads", args.threads_per_rank)
        replace_option(command, "--gp-environment-types", types.resolve())
        replace_option(command, "--gp-seed-archive", archive)
        replace_option(command, "--gp-observation-archive", "off")
        replace_option(command, "--gp-dimer-trace", "off")
        replace_option(command, "--gp-fit-only", work / "fit.json")
        if "--mlflow-store" in command:
            replace_option(command, "--mlflow-store", work / "mlruns")
        if args.report_level is not None:
            replace_option(command, "--report-level", args.report_level)
        if args.optimizer:
            replace_option(command, "--hyperparameter-mode", args.optimizer)
        if args.linalg_mode is not None:
            replace_option(command, "--linalg-mode", args.linalg_mode)
        if args.seed_noise is not None:
            replace_option(command, "--gp-seed-noise", args.seed_noise)
        if args.principled_nugget is not None:
            replace_option(command, "--principled-nugget", args.principled_nugget)
        if args.warm_start:
            command.append("--gp-fit-warm-start")
        if args.full_data:
            command.append("--gp-fit-full-data")
        if args.profile_splits:
            replace_option(command, "--profile-energy-split", "true")
            replace_option(command, "--profile-gradient-split", "true")
        if args.check_gradient:
            command.append("--gp-fit-check-gradient")
        if name == "corrected" and training_product:
            replace_option(command, "--training-product-library", training_product)
        product_specification = (option(command, "--training-product-library")
                                 if "--training-product-library" in command else None)
        product = training_product_path(product_specification)
        command = native_command(args, command)
        dump(work / "argv.json", command)
        dump(
            work / "runtime.json",
            {
                "gp_library": str(expected),
                "gp_library_sha256": digest(expected),
                "program_sha256": digest(program),
                "source_program": str(source_program),
                "source_program_sha256": digest(source_program),
                "training_product_specification": product_specification,
                "training_product_library": str(product) if product else None,
                "training_product_library_sha256": digest(product) if product else None,
                "arithmetic_environment": {
                    key: environment.get(key)
                    for key in ("OPENBLAS_CORETYPE", "OPENBLAS_NUM_THREADS",
                                "OMP_NUM_THREADS", "MKL_NUM_THREADS")
                },
            },
        )
        start = time.monotonic()
        with (work / "fit.log").open("w") as stream:
            result = subprocess.run(
                command,
                cwd=work,
                env=environment,
                stdout=stream,
                stderr=subprocess.STDOUT,
            )
        report = {
            "returncode": result.returncode,
            "wall_seconds": time.monotonic() - start,
        }
        if (work / "fit.json").exists():
            report.update(json.loads((work / "fit.json").read_text()))
        dump(work / "result.json", report)
        reports[name] = report
        dump(args.output / "comparison.json", reports)
        if report.get("oracle_calls") != 0:
            raise RuntimeError("fit replay did not report zero oracle calls")
    if native_input_files(native_argv) != recorded_inputs:
        raise RuntimeError("retained native input file changed during replay")
    for path, expected in source_hashes.items():
        if digest(Path(path) / "observations.rdb/data.mdb") != expected:
            raise RuntimeError("retained source archive changed")
    if args.warm_start and digest(seed_kernel) != kernel_sha256:
        raise RuntimeError("retained seed kernel changed")
    print(json.dumps(reports, indent=2))
    return 0 if all(record.get("returncode") == 0 for record in reports.values()) else 2


if __name__ == "__main__":
    raise SystemExit(main())
