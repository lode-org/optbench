"""Native process launch and CPU placement shared by molecular search stages."""
import os
import json
import platform
import re
from pathlib import Path
import sys
import tempfile
import time


def check_arithmetic(text, threads):
    """Use the driver's rank-zero report to verify the worker budget."""
    prefix = "[startup] linalg "
    records = [line.strip() for line in text.splitlines() if line.startswith(prefix)]
    expected = f"{prefix}arithmetic=rgsafemath threads={threads}"
    if records != [expected]:
        raise ValueError(f"expected one {expected!r} report, received {records!r}")
    return "rgsafemath"


def check_search_arithmetic(case, threads):
    """Check the band search and the dimer when refinement ran."""
    band = case / "band/gprn.log"
    dimer = case / "saddle/gprd.log"
    check_arithmetic(band.read_text(errors="replace"), threads)
    if dimer.is_file():
        check_arithmetic(dimer.read_text(errors="replace"), threads)


def profile_command(command):
    """Instrument each native rank without preloading the scheduler process."""
    mode = os.environ.get("GPR_NATIVE_PROFILE")
    if not mode:
        return command
    if mode not in ("talp", "nsys", "mpip", "perf", "perf_stat"):
        raise ValueError("GPR_NATIVE_PROFILE must be talp or nsys or mpip or perf or perf_stat")
    program = Path(command[0]).name
    if mode in ("perf", "perf_stat"):
        flag = "--perf" if mode == "perf" else "--perf-stat"
        return [sys.executable, str(Path(__file__).resolve()), flag, *command]
    if mode in ("talp", "mpip"):
        library_key = "GPR_TALP_LIBRARY" if mode == "talp" else "GPR_MPIP_LIBRARY"
        library = Path(os.environ[library_key]).resolve(strict=True)
        preload = str(library)
        if os.environ.get("LD_PRELOAD"):
            preload += ":" + os.environ["LD_PRELOAD"]
        if mode == "mpip":
            return ["/usr/bin/env", "LD_PRELOAD=" + preload,
                    "MPIP=" + os.environ.get("MPIP", "-k 4 -y -p"), *command]
        return ["/usr/bin/env", "LD_PRELOAD=" + preload,
                "DLB_ARGS=--talp=mpi,openmp --talp-summary=pop-metrics,process "
                "--talp-output-file=" + program + "-talp.json", *command]
    # Process IDs distinguish repeated stages; the application command and
    # MPI rank are retained by Nsight in each report.
    return [os.environ.get("GPR_NSYS_EXECUTABLE", "nsys"), "profile",
            "--trace=cuda,nvtx,osrt,mpi", "--mpi-impl=openmpi", "--sample=none",
            "--cpuctxsw=none", "--force-overwrite=false",
            "--output=" + program + "-nsys-%p", *command]


def training_product_uses_gpu(specification):
    """In-process CPU products do not request a Slurm GPU resource."""
    if not specification:
        return False
    if specification == "scheme2" or specification.startswith("scheme2:"):
        return "provider=cuda" in specification.split(":")
    return True


def native_command(args, command):
    program = Path(command[0]).name
    if "kernel_threads" in getattr(args, "kernel_execution_settings", {}):
        command = [*command, "--kernel-threads", str(args.kernel_execution_settings["kernel_threads"])]
    command = profile_command(command)
    threads = getattr(args, "threads_per_rank", 1)
    launcher = getattr(args, "mpi_launcher", None) or os.environ.get("GPR_MPI_LAUNCHER", "auto")
    if launcher not in ("auto", "srun", "mpirun"):
        raise ValueError("MPI launcher must be auto, srun or mpirun")
    slurm = bool(os.environ.get("SLURM_JOB_ID"))
    cpu_list = getattr(args, "mpi_cpu_list", None)
    if launcher == "srun" and (not slurm or cpu_list):
        raise ValueError("srun requires a Slurm allocation and no explicit MPI CPU list")
    isolated = getattr(args, "exclusive_step", False)
    if isolated and (not slurm or launcher == "mpirun" or cpu_list):
        raise ValueError("exclusive steps require Slurm placement with srun")
    if slurm and launcher != "mpirun" and not cpu_list:
        # Slurm placement depends on the topology configured by the scheduler.
        # Open MPI discovers physical cores for explicit mpirun placement.
        ranks = args.mpi_ranks or 1
        allocation_nodes = (os.environ.get("GPR_ALLOC_NODES")
                            or os.environ.get("SLURM_JOB_NUM_NODES", os.environ.get("SLURM_NNODES")))
        available_nodes = int(allocation_nodes) if allocation_nodes else 1
        nodes = getattr(args, "mpi_nodes", None)
        if nodes is None:
            nodes = min(ranks, available_nodes)
        if not 1 <= nodes <= min(ranks, available_nodes):
            raise ValueError("requested MPI nodes exceed ranks or the Slurm allocation")
        # The step owns the job's one GPU and every rank binds to it:
        # single:<ranks> is the number of tasks sharing each GPU, so
        # single:1 asks for one GPU per task and the step fails to start
        # when ranks > 1 with one GPU allocated.
        gpu_required = any(os.environ.get(name) for name in (
            "GPR_GPU_PREFIX", "GPR_ENVIRONMENT_GPU_LIBRARY", "GPR_KERNEL_FLOAT_LIB"))
        gpu_required = gpu_required or training_product_uses_gpu(os.environ.get("GPR_TRAINING_PRODUCT_LIB"))
        gpu = (["--gres=gpu:1", "--gpu-bind=single:" + str(ranks)] if gpu_required else [])
        layout = []
        if available_nodes > 1 or getattr(args, "mpi_nodes", None) is not None:
            layout.append("--nodes=" + str(nodes))
        if nodes > 1:
            layout.append("--distribution=block")
            if ranks % nodes == 0:
                layout.append("--ntasks-per-node=" + str(ranks // nodes))
        if isolated and gpu_required:
            raise ValueError("exclusive CPU steps cannot share a GPU")
        # Keep CPU ownership separate. The job memory limit covers the
        # whole panel, including the Python validation processes.
        placement = ["--exact", "--mem=0"] if isolated else ["--overlap"]
        if isolated and hasattr(args, "index") and program in ("gprn", "gprd"):
            # sacct rounds to whole seconds. Repeats can share both clocks.
            board = Path(getattr(args, "output", "")).name
            repeat = re.search(r"-r[1-9][0-9]*$", board)
            suffix = repeat.group() if repeat else ""
            placement.append(f"--job-name={program}-{args.index}{suffix}")
        return ["srun", "--mpi=pmix", *placement, *layout,
                "--ntasks=" + str(ranks),
                "--cpus-per-task=" + str(threads),
                "--hint=nomultithread", "--cpu-bind=verbose", *gpu, *command]
    if args.mpi_ranks is None and launcher == "auto":
        return command
    if getattr(args, "mpi_cpu_list", None) and threads != 1:
        raise ValueError("explicit MPI CPU lists require one thread per rank")
    return [
        "mpirun",
        "--np",
        str(args.mpi_ranks or 1),
        "--map-by",
        ("pe-list=" + args.mpi_cpu_list + ":ordered"
         if getattr(args, "mpi_cpu_list", None) else f"slot:PE={threads}"),
        "--bind-to",
        "core",
        "--report-bindings",
        *command,
    ]



def stage_timeout(args):
    """Bound a stage by both its own limit and the shared case deadline."""
    deadline = getattr(args, "case_deadline", None)
    if deadline is None:
        return args.timeout
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise TimeoutError("native case wall budget exhausted")
    return min(args.timeout, remaining) if args.timeout else remaining


def exec_perf(command):
    """Sample selected native ranks into standard perf data files."""
    selected = os.environ.get("GPR_PERF_RANKS")
    if selected is not None:
        names = selected.split(",")
        if any(not name.strip().isdigit() for name in names):
            raise ValueError("GPR_PERF_RANKS must be comma-separated nonnegative ranks")
        ranks = {int(name) for name in names}
        rank = next((os.environ[key] for key in
                     ("OMPI_COMM_WORLD_RANK", "PMI_RANK", "SLURM_PROCID")
                     if key in os.environ), "0")
        if int(rank) not in ranks:
            os.execvp(command[0], command)
            return
    descriptor, output = tempfile.mkstemp(
        prefix=Path(command[0]).name + "-perf-", suffix=".data", dir=".")
    os.close(descriptor)
    executable = os.environ.get("GPR_PERF_EXECUTABLE", "perf")
    os.execvp(executable, [executable, "record", "--event=cycles:u", "--freq=99",
                          "--call-graph=dwarf,8192", "--output=" + output,
                          "--", *command])


def exec_perf_stat(command):
    """Count each native rank with perf's standard separated output."""
    descriptor, output = tempfile.mkstemp(
        prefix=Path(command[0]).name + "-perf-stat-", suffix=".csv", dir=".")
    os.close(descriptor)
    executable = os.environ.get("GPR_PERF_EXECUTABLE", "perf")
    # Group cycles and instructions so their ratio uses the same intervals.
    # Perf records counter runtime and multiplexing coverage in every row.
    events = os.environ.get(
        "GPR_PERF_STAT_EVENTS",
        "{cycles:u,instructions:u},cache-references:u,cache-misses:u,branches:u,branch-misses:u")
    if not events.strip():
        raise ValueError("GPR_PERF_STAT_EVENTS must name at least one event")
    cpu = {}
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text().split("\n\n", 1)[0].splitlines():
            key, separator, value = line.partition(":")
            if separator and key.strip() in ("vendor_id", "model name", "cpu family",
                                              "model", "stepping", "flags"):
                cpu[key.strip()] = value.strip()
    metadata = {"hostname": platform.node(), "machine": platform.machine(),
                "kernel": platform.release(), "cpu": cpu,
                "affinity": sorted(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else None,
                "rank": os.environ.get("SLURM_PROCID", os.environ.get("OMPI_COMM_WORLD_RANK")),
                "events": events, "command": command}
    Path(output).write_text("# native-process " + json.dumps(metadata, sort_keys=True) + "\n")
    os.execvp(executable, [executable, "stat", "--no-big-num", "--append",
                          "--field-separator=;", "--event=" + events,
                          "--output=" + output, "--", *command])


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("--perf", "--perf-stat"):
        raise SystemExit("usage: native_launch.py (--perf | --perf-stat) PROGRAM [ARG ...]")
    runner = exec_perf if sys.argv[1] == "--perf" else exec_perf_stat
    runner(sys.argv[2:])
