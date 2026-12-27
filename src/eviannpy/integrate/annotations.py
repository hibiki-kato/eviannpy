from dataclasses import dataclass, replace
from pathlib import Path
from typing import Iterator

from ..heuristics import NONCODING_CLASSES
from ..io.annotation import Feature, read_features
from ..model import Interval, ModelSource, Origin, reference_origin
from .coding import ExonicCoordinates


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
class ChosenCds:
    """The CDS alignment a transcript is to carry, and how the two match."""

    reference_id: str
    origin: Origin
    class_code: str


@dataclass(frozen=True)
class Model:
    """A transcript as gffcompare annotated it, before its CDS is placed."""

    id: str
    header: Feature
    exons: tuple[Feature, ...]
    locus: str  # gffcompare's locus (XLOC)
    chosen: ChosenCds | None  # None for a noncoding model
    original_span: Interval  # before the exons were fitted to the CDS
    contained_in: str | None
    tpm: float | None

    @property
    def source(self) -> ModelSource:
        return ModelSource(self.header.source)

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
                     checking: bool = False) -> Iterator[Model]:
    for header, exons, last in _groups(path, {"transcript"}, {"exon"}):
        if not exons:
            continue
        attrs = header.attrs
        tid, code = attrs["ID"], attrs.get("class_code", "")
        reference, container = attrs.get("cmp_ref"), attrs.get("contained_in")
        locus = attrs.get("xloc", attrs.get("geneID", ""))
        transcript_name = names.get(tid, tid)
        _, _, tags = transcript_name.partition(":")
        tpm = _abundance(tags.partition(":")[2])
        original = Interval(header.start, header.end)
        if code in NONCODING_CLASSES:
            if len(exons) == 1 and not (checking and last):
                exons = ()
            yield Model(tid, header, exons, locus, None, original, container, tpm)
            continue
        if reference not in references:
            raise ValueError(f"Missing protein alignment {reference} for {tid}")
        alignment = references[reference]
        chosen = ChosenCds(reference, reference_origin(reference, alignment.header.source), code)
        exons = fit_exons(exons, alignment, last)
        if not last:
            header = replace(header, start=exons[0].start, end=exons[-1].end)
        yield Model(tid, header, exons, locus, chosen, original, container, tpm)


def _abundance(value: str) -> float | None:
    try:
        return float(value)
    except ValueError:
        return None
