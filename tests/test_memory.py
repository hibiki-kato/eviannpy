from pathlib import Path
import signal

import pytest

from eviannpy import memory
from eviannpy.stages import protein2genome
from eviannpy.stages.common import EvidenceInputs
from eviannpy.stages.protein2genome import align
from eviannpy.tools import ToolError


def test_default_limit_leaves_room_for_the_machine(monkeypatch):
    meminfo = "MemTotal: 104857600 kB\nMemAvailable: 83886080 kB\nCommitLimit: 52428800 kB\nCommitted_AS: 10485760 kB"
    monkeypatch.setattr(memory.Path, "read_text", lambda path: "0\n")
    assert memory.allowed_gb(meminfo) == 70
    monkeypatch.setattr(memory.Path, "read_text", lambda path: "2\n")
    assert memory.allowed_gb(meminfo) == 30


@pytest.mark.skipif(not Path("/proc/meminfo").exists(), reason="needs Linux")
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
