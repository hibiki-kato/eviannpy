from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import dataclass, replace
from pathlib import Path

from ..io.annotation import Feature, features, read_features


def utr_transcripts(coding: Path) -> Iterator[Feature]:
    parent = None
    tid = ""
    starts: dict[tuple[str, str], int] = {}
    utrs: dict[str, list[Feature]] = {"5p": [], "3p": []}
    for row in read_features(coding):
        if row.kind == "mRNA":
            for arm, exons in utrs.items():
                if exons:
                    yield replace(parent, start=starts[tid, arm], end=max(exon.end for exon in exons)).with_gff_attributes(
                        ID=f"{tid}.{arm}"
                    )
                    yield from exons
            parent = row
            tid = row.attrs.get("evidence_transcript_id", tid)
            utrs = {"5p": [], "3p": []}
        elif row.kind in {"five_prime_UTR", "three_prime_UTR"}:
            arm = "5p" if row.kind == "five_prime_UTR" else "3p"
            starts.setdefault((tid, arm), row.start)
            utrs[arm].append(replace(row, kind="exon").with_gff_attributes(Parent=f"{tid}.{arm}"))
    # The pinned UTR extractor flushes the preceding transcript at each mRNA.


def detect_exons(proteins: Path, annotated: Path) -> Iterator[str]:
    bounds = {row.attrs["ID"]: (row.start, row.end) for row in read_features(proteins) if row.kind == "gene"}
    active = False
    for row in read_features(annotated):
        if row.kind == "transcript":
            attrs = row.attrs
            active = False
            if attrs.get("class_code") not in {"k", "=", "j", "c", "m", "n", "o", "i", "y"}:
                continue
            tid, _, side = attrs["transcript_id"].rpartition(".")
            if side not in {"5p", "3p"} or row.strand not in {"+", "-"}:
                continue
            start, end = bounds.get(attrs.get("cmp_ref"), (0, 0))
            cut_right = (side == "5p") == (row.strand == "+")
            active = end <= row.end if cut_right else start >= row.start
        elif row.kind == "exon" and active:
            if (cut_right and end >= row.start) or (not cut_right and start <= row.end):
                yield f"{tid} {side} {row.start} {row.end} {row.strand} {start} {end}"


def remove_exons(annotated: Path, cuts: Iterable[str]) -> Iterator[str]:
    remove = set()
    ends = {}
    for cut in cuts:
        tid, side, start, end, strand, _, _ = cut.split()
        lo, hi = int(start), int(end)
        remove.add((tid, lo, hi, strand))
        cut_right = (side == "5p" and strand == "+") or (side == "3p" and strand == "-")
        if cut_right:
            ends[tid, lo] = hi
        else:
            ends[tid, hi] = lo
    with annotated.open() as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                yield line.rstrip("\n")
                continue
            row = Feature.parse(line)
            if row.kind == "exon":
                tid = row.attrs["transcript_id"]
                if (tid, row.start, row.end, row.strand) in remove:
                    continue
                row = replace(row, start=ends.get((tid, row.start), row.start), end=ends.get((tid, row.end), row.end))
            yield str(row)


@dataclass
class Bounds:
    cds_start: int | None = None
    exon_start: int | None = None
    cds_end: int = 0
    exon_end: int = 0


def detect_models(lines: Iterable[str]) -> Iterator[str]:
    bounds = defaultdict(Bounds)
    locus = tid = ""
    transcripts = []
    for row in features(lines):
        if row.kind in {"mRNA", "gene"}:
            attrs = row.attrs
            if list(attrs) == ["ID", "locus"]:
                tid = attrs["ID"]
                current_locus = attrs["locus"]
                if current_locus != locus:
                    yield from _readthroughs(transcripts, bounds)
                    transcripts = []
                    locus = current_locus
            bounds[tid].cds_end = 0
            bounds[tid].exon_end = 0
            transcripts.append(tid)
        elif row.kind == "CDS":
            region = bounds[tid]
            if region.cds_start is None:
                region.cds_start = row.start
            region.cds_end = max(region.cds_end, row.end)
        elif row.kind == "exon":
            region = bounds[tid]
            if region.exon_start is None:
                region.exon_start = row.start
            region.exon_end = max(region.exon_end, row.end)
    yield from _readthroughs(transcripts, bounds)


def _readthroughs(transcripts: list[str], bounds: dict[str, Bounds]) -> Iterator[str]:
    if len(transcripts) <= 4:
        return
    for skipped, tid in enumerate(transcripts):
        first = bounds[transcripts[1 if skipped == 0 else 0]]
        exon_end, cds_end = first.exon_end, first.cds_end
        for index, candidate in enumerate(transcripts):
            if skipped == index:
                continue
            region = bounds[candidate]
            if (region.exon_start or 0) > exon_end and (region.cds_start or 0) > cds_end:
                yield tid
                break
            exon_end = max(exon_end, region.exon_end)
            cds_end = max(cds_end, region.cds_end)
