from pathlib import Path
import signal
import subprocess
import sys

import pytest

from eviannpy import memory
from eviannpy.stages import protein2genome
from eviannpy.stages.common import EvidenceInputs
from eviannpy.stages.protein2genome import align
from eviannpy.tools import ToolError


@pytest.mark.parametrize("overcommit, expected", [("0", 70), ("2", 30)])
def test_default_limit_leaves_room_for_the_machine(tmp_path, monkeypatch, overcommit, expected):
    meminfo, policy = tmp_path / "meminfo", tmp_path / "overcommit"
    meminfo.write_text(
        "MemTotal: 104857600 kB\nMemAvailable: 83886080 kB\nCommitLimit: 52428800 kB\nCommitted_AS: 10485760 kB\n")
    policy.write_text(overcommit + "\n")
    monkeypatch.setattr(memory, "_MEMINFO", meminfo)
    monkeypatch.setattr(memory, "_OVERCOMMIT", policy)
    assert memory.allowed_gb() == expected


def test_run_members_are_this_process_and_its_descendants():
    processes = "  1 0 900 init\n 10 1 50 python\n 11 10 20 /opt/bin/perl\n 12 11 300 /opt/bin/miniprot\n 13 1 800 other\n"
    assert memory._run_members(processes, 10) == {
        10: (50 * 1024, "python"), 11: (20 * 1024, "perl"), 12: (300 * 1024, "miniprot"),
    }


def test_held_ram_covers_what_the_process_allocated():
    script = "import os; data = os.urandom(200 * 2**20); print(flush=True); input()"
    with subprocess.Popen([sys.executable, "-c", script], stdin=subprocess.PIPE, stdout=subprocess.PIPE) as process:
        process.stdout.readline()
        resident = memory._run_members(memory._processes(), process.pid)[process.pid][0]
        assert 200 * 2**20 <= memory._held(process.pid, resident) < 400 * 2**20
        process.communicate(b"\n")


def test_watch_stops_the_largest_process_and_the_run_goes_on():
    script = """
import subprocess, sys, threading
from eviannpy import memory
threading.Thread(target=memory._watch, args=(300 * 2**20, 0.1), daemon=True).start()
hold = "import time; data = b'x' * (int({}) * 2**20); time.sleep({})"
small = subprocess.Popen([sys.executable, "-c", hold.format(1, 4)])
large = subprocess.Popen([sys.executable, "-c", hold.format(500, 60)])
print(large.wait(), small.wait())
"""
    result = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True, timeout=60, check=True)
    assert result.stdout.splitlines()[-1] == "-9 0"
    assert result.stdout.count("over its limit") == 1


@pytest.mark.parametrize("requested, current, restarts", [
    (40, None, True), (None, None, True), (0, None, False),
    (40, 40, False), (None, 30, False), (40, 30, False), (20, 30, True),
])
def test_restart_only_for_a_new_limit(monkeypatch, requested, current, restarts):
    class Restarted(Exception):
        pass

    def restart(name, command):
        assert command[-2:] == ["-g", "genome.fna"]
        raise Restarted

    monkeypatch.setattr(memory, "_cgroup_limit", lambda: current and current * memory.GB)
    monkeypatch.setattr(memory, "_scope_works", lambda gigabytes: True)
    monkeypatch.setattr(memory.os, "execvp", restart)
    if restarts:
        with pytest.raises(Restarted):
            memory.limit_run(requested, ["-g", "genome.fna"])
    else:
        memory.limit_run(requested, ["-g", "genome.fna"])


class FailingMiniprot:
    """Fails with ``code`` above ``limit`` threads."""

    def __init__(self, code, limit):
        self.code, self.limit, self.threads = code, limit, []

    def run(self, *command, stdout):
        threads = command[command.index("-t") + 1]
        self.threads.append(threads)
        if threads > self.limit:
            raise ToolError(["miniprot"], self.code, Path("log"))
        stdout.touch()


@pytest.mark.parametrize("code, limit, expected", [
    (-signal.SIGKILL, 2, [8, 4, 2]), (-signal.SIGABRT, 4, [8, 4]), (-signal.SIGKILL, 0, [8, 4, 2, 1]), (1, 2, [8]),
])
def test_miniprot_retries_only_when_out_of_ram(tmp_path, monkeypatch, code, limit, expected):
    monkeypatch.chdir(tmp_path)
    Path("genome.fna").write_text(">a\nACGT\n")
    Path("proteins.faa.uniq").write_text(">p\nMA\n")
    tools = FailingMiniprot(code, limit)
    config = EvidenceInputs(Path("genome.fna"), Path("proteins.faa"), 8, 100_000)
    if expected[-1] <= limit:
        align(config, tools)
    else:
        with pytest.raises(ToolError):
            align(config, tools)
    assert tools.threads == expected


def test_long_proteins_run_apart_and_return_to_input_order(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(protein2genome, "LONG_PROTEIN", 3)
    Path("genome.fna").write_text(">a\nACGT\n")
    Path("proteins.faa.uniq").write_text(">p1\nMA\n>p2\nMAAAA\n>p3\nMC\n")
    calls = []

    class Miniprot:
        def run(self, *command, stdout):
            names = [line[1:].strip() for line in command[-1].open() if line.startswith(">")]
            calls.append((names, command[command.index("-t") + 1]))
            row = "a\tminiprot\t{}\t1\t3\t9\t+\t{}\t{}\n"
            stdout.write_text("##gff-version 3\n" + "".join(
                f"##PAF\t{name}\t5\n"
                + row.format("mRNA", ".", f"ID=MP1;Rank=1;Identity=1.0;Positive=1.0;Target={name} 1 1")
                + row.format("CDS", "0", "Parent=MP1") for name in names))

    align(EvidenceInputs(Path("genome.fna"), Path("proteins.faa"), 8, 100_000), Miniprot())
    assert calls == [(["p2"], 2), (["p1", "p3"], 8)]
    genes = [line for line in Path("genome.fna.proteins.faa.uniq.palign.gff").read_text().splitlines() if "\tgene\t" in line]
    assert [gene.split("ID=")[1][:2] for gene in genes] == ["p1", "p2", "p3"]
