"""Run one child inside the protocol wall and kill its process group."""

from __future__ import annotations

import os
import signal
import subprocess
from pathlib import Path

# One BLAS/OpenMP thread, the same set protocol.pin_one_thread writes.
# fmlip_relay.py repeats these names. OPTIM copies that file out of the tree,
# so the relay does not import this module.
THREAD_NAMES = (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
)


def thread_env(base: dict[str, str] | None = None) -> dict[str, str]:
    """Copy an environment and pin it to one BLAS and OpenMP thread."""
    env = dict(os.environ if base is None else base)
    for name in THREAD_NAMES:
        env[name] = "1"
    return env


def _descendants(pid: int) -> list[int]:
    """Children of ``pid``, including sessions a child created with setsid."""
    children: dict[int, list[int]] = {}
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit():
            continue
        try:
            text = (entry / "stat").read_text()
        except OSError:
            continue
        tail = text.rsplit(")", 1)[-1].split()
        if len(tail) < 2:
            continue
        parent = int(tail[1])
        children.setdefault(parent, []).append(int(entry.name))
    found: list[int] = []
    stack = list(children.get(pid, []))
    while stack:
        child = stack.pop()
        found.append(child)
        stack.extend(children.get(child, []))
    return found


def kill_process_tree(pid: int) -> None:
    """Kill ``pid``, its group, and children that left the group."""
    for child in reversed(_descendants(pid)):
        try:
            os.kill(child, signal.SIGKILL)
        except ProcessLookupError:
            pass
    try:
        os.killpg(pid, signal.SIGKILL)
    except ProcessLookupError:
        pass
    try:
        os.kill(pid, signal.SIGKILL)
    except ProcessLookupError:
        pass


def run_bounded(
    argv: list[str],
    cwd: Path,
    env: dict[str, str],
    seconds: float,
    pass_fds: tuple[int, ...] = (),
):
    """Return ``(returncode, stdout, stderr, timed_out)``.

    The return code is None when the wall fires.
    The child is a session leader, so a group signal reaches helpers it spawned.
    A child that calls setsid leaves that group.
    Those descendants are read from /proc and killed before the group signal.
    The child keeps ``pass_fds`` open, and with them any flock they hold.
    """
    proc = subprocess.Popen(
        argv,
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        errors="replace",
        start_new_session=True,
        pass_fds=pass_fds,
    )
    try:
        stdout, stderr = proc.communicate(timeout=seconds)
    except subprocess.TimeoutExpired:
        kill_process_tree(proc.pid)
        stdout, stderr = proc.communicate()
        return None, stdout or "", stderr or "", True
    return proc.returncode, stdout or "", stderr or "", False
