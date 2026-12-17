from collections.abc import Iterator
from dataclasses import replace
from itertools import chain, groupby
from operator import itemgetter
from pathlib import Path
import heapq
import re

from ..io import fasta
from ..io.annotation import Feature, write_lines
from ..tools import SORT_ENV, ToolError, Tools
from .common import EvidenceInputs


_ALIGNMENT = re.compile(r"^ID=\S+;Rank=\S+;Identity=(\d+\.\d+);Positive=(\d+\.\d+);.*Target=(\S+)\s\d+\s\d+$")

# One titin-size protein can take more than 10 GB, and related species put hundreds of them side by side. They are
# aligned in a pass of their own, on few threads.
LONG_PROTEIN = 10_000
LONG_PROTEIN_THREADS = 2


def deduplicate(config: EvidenceInputs, tools: Tools) -> None:
    sequence_table = Path("protein-sequences.txt")
    with sequence_table.open("w") as table:
        name = ""
        for line in fasta.one_line(config.proteins):
            if line.startswith(">"):
                name = line.split()[0]
            else:
                sequence = line.split()
                print(name, sequence[0] if sequence else "", file=table)
    sorted_table = Path("protein-sequences.sorted.txt")
    tools.run("sort", "-S", "10%", "-k2,2", sequence_table, stdout=sorted_table, env=SORT_ENV)
    with sorted_table.open() as rows, config.unique_proteins.open("w") as out:
        for sequence, duplicates in groupby(rows, key=lambda row: row.rstrip("\n").partition(" ")[2]):
            name = next(duplicates).partition(" ")[0]
            print(name.replace(":", "_"), sequence.replace(":", "_"), sep="\n", file=out)


def align(config: EvidenceInputs, tools: Tools) -> None:
    order, long = {}, set()
    for name, sequence in _sequences(config.unique_proteins):
        order.setdefault(name, len(order))
        if len(sequence) > LONG_PROTEIN:
            long.add(name)
    if long:
        paths = Path("long-proteins.faa"), Path("short-proteins.faa")
        with paths[0].open("w") as long_file, paths[1].open("w") as short_file:
            for name, sequence in _sequences(config.unique_proteins):
                print(f">{name}", sequence, sep="\n", file=long_file if name in long else short_file)
        passes = zip(paths, (min(LONG_PROTEIN_THREADS, config.threads), config.threads))
        alignments = [_miniprot(config, tools, path, threads) for path, threads in passes if path.stat().st_size]
    else:
        alignments = [_miniprot(config, tools, config.unique_proteins, config.threads)]
    # Put the alignments back in the order of the input proteins, as one miniprot run would write them.
    merged = heapq.merge(*(_by_query(path, order) for path in alignments), key=itemgetter(0))
    rows = chain.from_iterable(lines for _, lines in merged)
    write_lines(config.file(f"{config.unique_proteins}.palign.gff"), _convert(rows))


def _sequences(path: Path) -> Iterator[tuple[str, str]]:
    name = ""
    for line in fasta.one_line(path):
        if line.startswith(">"):
            name = (line[1:].split() or [""])[0]
        else:
            yield name, line.strip()


def _miniprot(config: EvidenceInputs, tools: Tools, proteins: Path, threads: int) -> Path:
    kmer = 6 if config.genome.stat().st_size > 1_000_000_000 else 5
    output = Path(f"{proteins.name}.miniprot.gff")
    while True:
        try:
            tools.run("miniprot", "-p", 0.95, "-N", 20, "-k", kmer, "-t", threads, "-G", config.max_intron,
                      "--gff", config.genome, proteins, stdout=output)
            return output
        except ToolError as error:
            # Each thread holds one protein's alignment, so fewer threads need less RAM and give the same output.
            if not error.out_of_memory or threads == 1:
                raise
            threads //= 2
            print(f"miniprot ran out of RAM, retrying with -t {threads}", flush=True)


def _by_query(path: Path, order: dict[str, int]) -> Iterator[tuple[int, list[str]]]:
    index, lines = -1, []
    with path.open() as rows:
        for line in rows:
            if line.startswith("##PAF\t"):
                yield index, lines
                index, lines = order[line.split("\t", 2)[1]], []
            lines.append(line)
    yield index, lines


def _convert(rows: Iterator[str]) -> Iterator[Feature]:
    seen = set()
    output = []
    parent = None
    count = 0
    for line in rows:
        if line.startswith("#") or not line.strip():
            continue
        row = Feature.parse(line)
        if row.kind == "mRNA":
            if len(output) > 1:
                yield from output
            output = []
            parent = None
            match = _ALIGNMENT.match(row.annotation)
            if match:
                identity, positive, target = match.groups()
                mid = (row.start + row.end) / 2
                candidate = f"{target}:{row.seqid.replace(';', '_')}:{mid:.15g}"
                if candidate not in seen:
                    parent = candidate
                    seen.add(parent)
                    count = 1
                    gene = replace(row, kind="gene")
                    output.append(gene.with_gff_attributes(
                        ID=parent, geneID=parent, identity=f"{float(positive) * 100:.15g}",
                        similarity=f"{float(identity) * 100:.15g}",
                    ))
        elif row.kind.upper() == "CDS" and parent is not None:
            if count > 1:
                if row.strand == "+":
                    start, end = last_base + 1, row.start - 1
                else:
                    start, end = row.end + 1, last_base - 1
                intron = replace(row, kind="intron", start=start, end=end)
                output.append(intron.with_gff_attributes(ID=f"intron-{parent}-{count - 1}", Parent=parent))
            for kind in ("cds", "exon"):
                output.append(replace(row, kind=kind).with_gff_attributes(ID=f"{kind}-{parent}-{count}", Parent=parent))
            last_base = row.end if row.strand == "+" else row.start
            count += 1
    if len(output) > 1:
        yield from output
