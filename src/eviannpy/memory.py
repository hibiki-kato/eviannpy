"""A RAM limit for a whole run, eviannpy and every tool together, so that a large genome cannot take down the machine.

With systemd 253 or later, eviannpy restarts itself in a scope (a cgroup) and the kernel enforces the limit. Elsewhere
(older Linux, macOS) a thread adds up the RAM of the run every second. Both stop only the largest process, so eviannpy
can report it or retry.
"""

from collections.abc import Sequence
from pathlib import Path
import ctypes
import os
import signal
import subprocess
import sys
import threading
import time


GB = 2**30
_CGROUPS = Path("/sys/fs/cgroup")
_OWN_CGROUP = Path("/proc/self/cgroup")
_MEMINFO = Path("/proc/meminfo")
_OVERCOMMIT = Path("/proc/sys/vm/overcommit_memory")


def allowed_gb() -> int:
    """RAM this run may take: what is free now, less 10% of the machine (at least 2 GB) for everything else."""
    total = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    free = total  # macOS compresses and swaps out other programs, so start from all of its RAM
    if _MEMINFO.exists():
        kilobytes = {name: int(value.split()[0]) for name, value in
                     (line.split(":") for line in _MEMINFO.read_text().splitlines())}
        free = kilobytes["MemAvailable"]
        if _OVERCOMMIT.read_text().strip() == "2":
            # The kernel then refuses allocations above a total shared by all users, even while RAM is free.
            free = min(free, kilobytes["CommitLimit"] - kilobytes["Committed_AS"])
        total, free = kilobytes["MemTotal"] * 1024, free * 1024
    return max(1, (free - max(2 * GB, total // 10)) // GB)


def _cgroup_limit() -> int | None:
    """The tightest limit on this process's cgroup and its parents, in bytes."""
    if not _OWN_CGROUP.exists():
        return None
    path = next((line[3:] for line in _OWN_CGROUP.read_text().splitlines() if line.startswith("0::")), "/")
    group = _CGROUPS / path.lstrip("/")
    limits = []
    while group.is_relative_to(_CGROUPS) and group != _CGROUPS:
        try:
            limits.append(int((group / "memory.max").read_text()))
        except (OSError, ValueError):  # no memory controller, or "max"
            pass
        group = group.parent
    return min(limits, default=None)


def _scope(gigabytes: int) -> list[str]:
    # OOMPolicy=continue: the rest of the run goes on when the kernel kills one process.
    return ["systemd-run", "--user", "--scope", "--quiet", "-p", f"MemoryMax={gigabytes}G", "-p", "MemorySwapMax=0",
            "-p", "OOMPolicy=continue", "--"]


def _scope_works(gigabytes: int) -> bool:
    show_limit = 'cat "/sys/fs/cgroup$(sed -n s/^0:://p /proc/self/cgroup)/memory.max"'
    try:
        probe = subprocess.run([*_scope(gigabytes), "sh", "-c", show_limit], stdin=subprocess.DEVNULL,
                               capture_output=True, text=True, timeout=20, check=False)
    except (OSError, subprocess.TimeoutExpired):
        return False
    return probe.stdout.strip() == str(gigabytes * GB)


def _processes() -> str:
    return subprocess.run(["ps", "-axo", "pid=,ppid=,rss=,comm="], stdin=subprocess.DEVNULL, capture_output=True,
                          text=True, check=True).stdout


def _run_members(processes: str, root: int) -> dict[int, tuple[int, str]]:
    """Resident size in bytes and name of ``root`` and all its descendants, from ``ps`` output."""
    rows = {}
    children = {}
    for line in processes.splitlines():
        pid, parent, kilobytes, name = line.split(maxsplit=3)
        rows[int(pid)] = int(kilobytes) * 1024, os.path.basename(name)
        children.setdefault(int(parent), []).append(int(pid))
    members = {}
    pending = [root]
    while pending:
        pid = pending.pop()
        if pid in rows and pid not in members:
            members[pid] = rows[pid]
            pending.extend(children.get(pid, ()))
    return members


def _held(pid: int, resident: int) -> int:
    """RAM a process holds. macOS compresses and swaps out memory, which the resident size leaves out."""
    if sys.platform != "darwin":
        return resident
    usage = (ctypes.c_uint64 * 12)()  # struct rusage_info_v0: a 16-byte UUID, then ten counters
    if ctypes.CDLL(None).proc_pid_rusage(pid, 0, usage):
        return resident  # the process has ended
    return usage[9]  # ri_phys_footprint


def _watch(limit: int, interval: float = 1) -> None:
    """Kill the largest process of this run whenever the run holds more than ``limit`` bytes."""
    stopping = None
    while True:
        time.sleep(interval)
        try:
            members = {pid: (_held(pid, resident), name)
                       for pid, (resident, name) in _run_members(_processes(), os.getpid()).items()}
        except (OSError, ValueError, subprocess.CalledProcessError):
            continue
        # A killed process needs time to give its RAM back; do not kill another one meanwhile.
        if members.get(stopping, (0, ""))[0]:
            continue
        stopping = None
        total = sum(size for size, _ in members.values())
        if total > limit:
            stopping = max(members, key=lambda pid: members[pid][0])
            size, name = members[stopping]
            print(f"The run holds {total / GB:.1f} GB of RAM, over its limit: stopping {name} ({size / GB:.1f} GB)",
                  flush=True)
            try:
                os.kill(stopping, signal.SIGKILL)
            except ProcessLookupError:
                stopping = None


def limit_run(requested_gb: int | None, argv: Sequence[str]) -> None:
    """Apply --max-ram, or the RAM the system can spare now when it is not given. 0 means no limit."""
    if requested_gb == 0:
        return
    current = _cgroup_limit()
    if current is not None and (requested_gb is None or current <= requested_gb * GB):
        print(f"RAM limit: {current / GB:.0f} GB", flush=True)
        return
    gigabytes = requested_gb or allowed_gb()
    if _scope_works(gigabytes):
        command = [*_scope(gigabytes), sys.executable, "-P", "-m", "eviannpy", *argv]
        os.execvp(command[0], command)
    _processes()  # fail now, not in the thread, when ps is missing
    threading.Thread(target=_watch, args=(gigabytes * GB,), daemon=True).start()
    print(f"RAM limit: {gigabytes} GB, checked every second", flush=True)
