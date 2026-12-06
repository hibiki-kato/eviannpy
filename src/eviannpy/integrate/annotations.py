from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterator

from ..io.annotation import Feature, read_features
from ..model import CdsCandidate, Interval, Transcript
from .coding import ExonicCoordinates


NONCODING_CLASSES = frozenset("iyuox")
CODING_CLASSES = ("=", "k", "j", "m", "n")
SOURCES = ("StringTie", "EviAnnP", "EviAnnE")


@dataclass(frozen=True)
class Alignment:
    header: Feature
    cds: tuple[Feature, ...]

    @property
    def span(self) -> Interval:
        return Interval(self.header.start, self.header.end)

    @property
    def length(self) -> int:
        return sum(part.end - part.start + 1 for part in self.cds)


@dataclass(frozen=True)
class Model:
    transcript: Transcript
    header: Feature
    exons: tuple[Feature, ...]
    locus: str
    chosen: CdsCandidate | None
    original_span: Interval
    contained: bool

    @property
    def coordinates(self) -> ExonicCoordinates:
        return ExonicCoordinates(tuple(Interval(row.start, row.end) for row in self.exons), self.header.strand)


def aligned_cds_offsets(model: Model, reference: Alignment) -> tuple[int, int]:
    position = reference.span.end if model.header.strand == "-" else reference.span.start
    start = model.coordinates.offset(position)
    return start, start + reference.length


def _groups(path: Path, headers: set[str], children: set[str]) -> Iterator[tuple[Feature, tuple[Feature, ...], bool]]:
    header = None
    parts = []
    for row in read_features(path):
        if row.kind in headers:
            if header is not None:
                yield header, tuple(parts), False
            header, parts = row, []
        elif row.kind.lower() in children and header is not None:
            parts.append(row)
    if header is not None:
        yield header, tuple(parts), True


def alignments(path: Path) -> dict[str, Alignment]:
    result = {}
    for header, cds, _ in _groups(path, {"gene"}, {"cds"}):
        identity = header.attrs["ID"]
        if identity in result:
            raise ValueError(f"Duplicate protein alignment {identity}")
        result[identity] = Alignment(header, cds)
    return result


def fit_exons(exons: tuple[Feature, ...], alignment: Alignment, last: bool) -> tuple[Feature, ...]:
    if last:
        fitted = list(exons)
        fitted[0] = replace(fitted[0], start=min(fitted[0].start, alignment.span.start))
        fitted[-1] = replace(fitted[-1], end=max(fitted[-1].end, alignment.span.end))
        return tuple(fitted)
    if not alignment.cds:
        return exons

    left, right = alignment.cds[0], alignment.cds[-1]
    if exons[0].start > left.start:
        first = exons[0]
        if first.start <= left.end:
            exons = (replace(first, start=left.start), *exons[1:])
        else:
            for i, segment in enumerate(alignment.cds[1:], 1):
                if segment.end == first.end:
                    exons = (*[replace(first, start=p.start, end=p.end) for p in alignment.cds[:i + 1]], *exons[1:])
                    break
    if exons[-1].end < right.end:
        terminal = exons[-1]
        if terminal.end >= right.start:
            exons = (*exons[:-1], replace(terminal, end=right.end))
        else:
            for i in range(len(alignment.cds) - 2, -1, -1):
                if alignment.cds[i].start == terminal.start:
                    exons = (*exons[:-1], *[replace(terminal, start=p.start, end=p.end) for p in alignment.cds[i:]])
                    break
    return exons


def annotated_models(path: Path, references: dict[str, Alignment], *, names: dict[str, str],
                     pools: dict[str, Transcript] | None = None, checking: bool = False) -> Iterator[Model]:
    pools = pools or {}
    for header, exons, last in _groups(path, {"transcript"}, {"exon"}):
        if not exons:
            continue
        attrs = header.attrs
        tid, code = attrs["ID"], attrs.get("class_code", "")
        reference = attrs.get("cmp_ref")
        locus = attrs.get("xloc", attrs.get("geneID", ""))
        if header.source == "EviAnnP" and tid.endswith("_EXTERNAL"):
            reference = tid
        transcript_name = names.get(tid, tid)
        _, _, tags = transcript_name.partition(":")
        tpm = _abundance(tags.partition(":")[2])
        candidate_list = pools[tid].candidates if tid in pools else ()
        transcript = Transcript(tid, header.seqid, header.strand, header.source,
                                tuple(Interval(e.start, e.end) for e in exons), tpm, candidate_list)
        original = Interval(header.start, header.end)
        if code in NONCODING_CLASSES:
            if len(exons) > 1 or checking and last:
                yield Model(transcript, header, exons, locus, None, original, "contained_in" in attrs)
            else:
                yield Model(transcript, header, (), locus, None, original, "contained_in" in attrs)
            continue
        if reference and reference.endswith("_EXTERNAL") and code not in {"=", "k"}:
            continue
        if reference not in references:
            raise ValueError(f"Missing protein alignment {reference} for {tid}")
        alignment = references[reference]
        chain = tuple(Interval(part.start, part.end) for part in alignment.cds)
        origin = ("external" if reference.endswith("_EXTERNAL") else
                  "abinitio" if alignment.header.source == "SNAP" else
                  "transcript" if reference.startswith("XLOC_") else "protein")
        selected = next((candidate for candidate in candidate_list if candidate.reference_id == reference), None)
        if selected is None:
            selected = CdsCandidate(reference, origin, code, chain, 0, 0)
            transcript = replace(transcript, candidates=(*candidate_list, selected))
        else:
            selected = replace(selected, class_code=code, origin=origin)
        exons = fit_exons(exons, alignment, last)
        if not last:
            header = replace(header, start=exons[0].start, end=exons[-1].end)
        contained = ("contained_in" in attrs and not (tid.endswith("_EXTERNAL") or transcript_name.endswith("_EXTERNAL"))
                     and not (header.source == "EviAnnP" and attrs["contained_in"].startswith(("MSTRG", "STRG"))))
        yield Model(transcript, header, exons, locus, selected, original, contained)


def _abundance(value: str) -> float | None:
    try:
        return float(value)
    except ValueError:
        return None
