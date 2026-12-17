"""A RAM limit for a whole run, so that a large genome cannot take down the machine.

With systemd 253 or later, eviannpy restarts itself in a scope (a cgroup) that limits the total of eviannpy and every
tool. Elsewhere on Linux the limit applies to each process on its own.
"""

from collections.abc import Sequence
from pathlib import Path
import os
import resource
import subprocess
import sys


GB = 2**30
_CGROUPS = Path("/sys/fs/cgroup")


def allowed_gb(meminfo: str) -> int:
    """RAM this run may take: what is free now, less 10% of the machine (at least 2 GB) for everything else."""
    kilobytes = {name: int(value.split()[0]) for name, value in
                 (line.split(":") for line in meminfo.splitlines())}
    free = kilobytes["MemAvailable"]
    if Path("/proc/sys/vm/overcommit_memory").read_text().strip() == "2":
        # The kernel then refuses allocations above a total shared by all users, even while RAM is free.
        free = min(free, kilobytes["CommitLimit"] - kilobytes["Committed_AS"])
    reserve = max(2 * GB, kilobytes["MemTotal"] * 1024 // 10)
    return max(1, (free * 1024 - reserve) // GB)


def _cgroup_limit() -> int | None:
    """The tightest limit on this process's cgroup and its parents, in bytes."""
    path = next((line[3:] for line in Path("/proc/self/cgroup").read_text().splitlines() if line.startswith("0::")), "/")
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
    # OOMPolicy=continue: only the process that overruns is killed, so eviannpy can report it or retry.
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


def limit_run(requested_gb: int | None, argv: Sequence[str]) -> None:
    """Apply --max-ram, or the RAM the system can spare now when it is not given. 0 means no limit."""
    if requested_gb == 0:
        return
    meminfo = Path("/proc/meminfo")
    if not meminfo.exists():
        if requested_gb is not None:
            raise RuntimeError("--max-ram needs Linux")
        return
    current = _cgroup_limit()
    if current is not None and (requested_gb is None or current <= requested_gb * GB):
        print(f"RAM limit: {current / GB:.0f} GB for the whole run", flush=True)
        return
    gigabytes = requested_gb or allowed_gb(meminfo.read_text())
    if _scope_works(gigabytes):
        command = [*_scope(gigabytes), sys.executable, "-P", "-m", "eviannpy", *argv]
        os.execvp(command[0], command)
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    tightest = min(limit for limit in (gigabytes * GB, soft, hard) if limit != resource.RLIM_INFINITY)
    resource.setrlimit(resource.RLIMIT_AS, (tightest, hard))
    print(f"RAM limit: {gigabytes} GB per process (a limit on the total needs systemd 253 or later)", flush=True)
