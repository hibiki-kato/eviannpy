from collections import Counter
from collections.abc import Iterable, Iterator
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from itertools import groupby, pairwise
from pathlib import Path
import re

from ..io.annotation import Feature, read_features
from ..io.reads import fasta_sequences
from ..tools import SORT_ENV, Tools
from .common import EvidenceInputs, write_lines


_CIGAR = re.compile(r"(\d+)([A-Z=])")
_TRANSCRIPT_ID = re.compile(r'transcript_id "([^"]+)";')


def run(config: EvidenceInputs, tools: Tools, bams: tuple[str, ...], gtfs: tuple[str, ...]) -> None:
    genome = fasta_sequences(config.genome)

    def count(bam: str) -> Counter:
        with tools.lines("samtools", "view", bam) as alignments:
            return _junction_counts(alignments)

    totals = Counter()
    with ThreadPoolExecutor(max_workers=min(4, len(bams))) as executor:
        for counts in executor.map(count, bams):
            totals.update(counts)
    unsorted = write_lines(Path("junctions.unsorted.bed"), (
        f"{seqid}\t{start}\t{end}\tJUNC\t{count}\t{_strand(genome[seqid], start, end)}"
        for (seqid, start, end), count in totals.items()
    ))
    tools.run("sort", "-k1,1", "-k2,3n", "-S", "10%", unsorted, stdout=config.file("junc.bed"), env=SORT_ENV)
    target = config.file("merged.gtf")
    if len(gtfs) == 1:
        write_lines(target, _name_transcripts(read_features(Path(gtfs[0]))))
        return
    prefix = config.file("tmp")
    tools.run("gffcompare", "-ST", *gtfs, "-o", prefix, "-p", "MSTRG")
    sample_count = len(gtfs) - int("tissue0.bam.sorted.bam.gtf" in gtfs)
    abundance = _abundance(Path(f"{prefix}.tracking"))
    combined = _settle_ties(Path(f"{prefix}.combined.gtf"), gtfs)
    write_lines(target, _name_transcripts(combined, abundance, sample_count))


def _settle_ties(combined: Path, gtfs: tuple[str, ...]) -> Iterator[Feature]:
    """Give each intron chain the ends of its longest transcript, the first sample's when lengths are equal.

    gffcompare does the same, but orders equal lengths by memory address: the first sample on Linux, random on macOS.
    """
    ends = {}
    for gtf in gtfs:
        for introns, transcript, _ in _models(Path(gtf)):
            span = transcript.start, transcript.end
            ends[introns] = max(ends.get(introns, span), span, key=lambda span: span[1] - span[0])  # ties: first
    for introns, transcript, exons in _models(combined):
        if len(exons) > 1 and introns in ends:
            start, end = ends[introns]
            transcript = replace(transcript, start=start, end=end)
            exons[0] = replace(exons[0], start=start)
            exons[-1] = replace(exons[-1], end=end)
        yield from (transcript, *exons)


def _models(path: Path) -> Iterator[tuple[tuple, Feature, list[Feature]]]:
    for _, rows in groupby(read_features(path), key=lambda row: _TRANSCRIPT_ID.search(row.annotation)[1]):
        transcript, *exons = rows
        introns = tuple((left.end, right.start) for left, right in pairwise(exons))
        yield (transcript.seqid, transcript.strand, introns), transcript, exons


def _junction_counts(rows: Iterator[str]) -> Counter[tuple[str, int, int]]:
    counts = Counter()
    for line in rows:
        _, _, seqid, position, _, cigar, _ = line.split("\t", 6)
        if "N" not in cigar:
            continue
        offset = int(position) - 1
        for width, operation in _CIGAR.findall(cigar):
            length = int(width)
            if operation == "N":
                counts[seqid, offset, offset + length] += 1
            if operation in {"M", "X", "D", "=", "N"}:
                offset += length
    return counts


def _strand(sequence: bytes, start: int, end: int) -> str:
    ends = (sequence[start:start + 1] + sequence[end - 1:end]).upper()
    support = ends.count(b"G") - ends.count(b"C")
    if support > 0:
        return "+"
    if support < 0:
        return "-"
    return "."


def _abundance(tracking: Path) -> dict[str, tuple[int, str]]:
    abundance = {}
    with tracking.open() as stream:
        for line in stream:
            columns = line.split()
            tid = columns[0].split("|", 1)[0]
            count = 0
            maximum = "0"
            for column in columns[3:]:
                if column.startswith("q"):
                    count += 1
                    tpm = column.split("|")[4]
                    if float(tpm) > float(maximum):
                        maximum = tpm
            abundance[tid] = (count, maximum)
    return abundance


def _name_transcripts(rows: Iterable[Feature], abundance: dict[str, tuple[int, str]] | None = None,
                      sample_count: int = 1) -> Iterator[str]:
    threshold = sample_count / 10
    previous = replacement = None
    keep = False
    for row in rows:
        if row.kind == "transcript":
            attrs = row.attrs
            previous = attrs["transcript_id"]
            if abundance is None:
                replacement = f"M{previous}:1:{attrs.get('TPM', '1')}"
                keep = True
            else:
                count, tpm = abundance[previous]
                replacement = f"{previous}:{count}:{tpm}"
                keep = count >= threshold or float(tpm) >= 100
        if keep:
            yield _TRANSCRIPT_ID.sub(
                lambda match: f'transcript_id "{replacement}";' if match[1] == previous else match[0],
                str(row), count=1,
            )
