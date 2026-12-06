from collections.abc import Iterator
from dataclasses import replace
from itertools import groupby
from pathlib import Path
import re

from ..io.annotation import Feature, write_lines
from ..tools import Tools
from .common import EvidenceInputs


_ALIGNMENT = re.compile(r"^ID=\S+;Rank=\S+;Identity=(\d+\.\d+);Positive=(\d+\.\d+);.*Target=(\S+)\s\d+\s\d+$")


def deduplicate(config: EvidenceInputs, tools: Tools) -> None:
    records = tools.run("ufasta", "one", stdin=config.proteins).decode()
    sequence_table = Path("protein-sequences.txt")
    with sequence_table.open("w") as table:
        name = ""
        for line in records.splitlines():
            if line.startswith(">"):
                name = line.split()[0]
            else:
                sequence = line.split()
                print(name, sequence[0] if sequence else "", file=table)
    sorted_table = Path("protein-sequences.sorted.txt")
    tools.run("sort", "-S", "10%", "-k2,2", sequence_table, stdout=sorted_table)
    with sorted_table.open() as rows, config.unique_proteins.open("w") as out:
        for sequence, duplicates in groupby(rows, key=lambda row: row.rstrip("\n").partition(" ")[2]):
            name = next(duplicates).partition(" ")[0]
            print(name.replace(":", "_"), sequence.replace(":", "_"), sep="\n", file=out)


def align(config: EvidenceInputs, tools: Tools) -> None:
    kmer = 6 if config.genome.stat().st_size > 1_000_000_000 else 5
    with tools.lines("miniprot", "-p", 0.95, "-N", 20, "-k", kmer, "-t", config.threads,
                     "-G", config.max_intron, "--gff", config.genome, config.unique_proteins) as rows:
        write_lines(config.file(f"{config.unique_proteins}.palign.gff"), _convert(rows))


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
