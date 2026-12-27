"""Place the chosen CDS on one transcript, or reject it (flowchart F2-F8)."""

from dataclasses import dataclass, replace
from functools import cached_property

import numpy as np

from ..heuristics import MIN_ALIGNMENT_FRACTION, STRONG_MATCH_CLASSES, TERMINAL_FLANK
from ..model import Interval, ModelSource
from .annotations import Alignment, Model, aligned_cds_offsets
from .coding import CodonPositions, STARTS, extend_cds, outside_transcript, stops_for, subsequence


@dataclass(frozen=True)
class ResolvedCds:
    model: Model
    region: Interval
    start_codon: str
    stop_codon: str

    @cached_property
    def first_exon(self) -> int:
        """Index of the exon where the CDS begins on the genome."""
        start = self.region.start
        return next((i for i, exon in enumerate(self.model.exons) if exon.start <= start <= exon.end), 0)

    @cached_property
    def last_exon(self) -> int:
        end, exons = self.region.end, self.model.exons
        return next((i for i in range(len(exons) - 1, -1, -1) if exons[i].start <= end <= exons[i].end),
                    len(exons) - 1)

    @cached_property
    def chain(self) -> tuple[tuple[int, int], ...]:
        """The genomic start and end of each CDS segment."""
        exons, low, high = self.model.exons, self.first_exon, self.last_exon
        if low >= high:
            return ((self.region.start, self.region.end),)
        return ((self.region.start, exons[low].end),
                *((exon.start, exon.end) for exon in exons[low + 1:high]),
                (exons[high].start, self.region.end))


def _adjusted_exons(model: Model, before: bytes, after: bytes) -> Model:
    adjusted = model.coordinates.with_flanks(len(before), len(after))
    exons = tuple(replace(row, start=new.start, end=new.end) for row, new in zip(model.exons, adjusted.exons))
    return replace(model, exons=exons)


def resolve_cds(model: Model, reference: Alignment, genome: bytes, mitochondrial: bool,
                repair: tuple[int, int] | None, donor: np.ndarray | None,
                acceptor: np.ndarray | None, partial: bool) -> ResolvedCds | None:
    """F2-F8: put the chosen CDS on the transcript, or return None to drop it. External CDSs are taken as given."""
    # F2: place the CDS (or its repaired frame) on the transcript.
    coordinates = model.coordinates
    sequence = coordinates.sequence(genome)
    start, end = repair if repair is not None else aligned_cds_offsets(model, reference)
    original_length = end - start
    invalid_start, invalid_end = outside_transcript(start, end, len(sequence))
    if invalid_start and invalid_end:
        return None
    if invalid_start:
        start = end % 3
    if invalid_end:
        end = len(sequence) - (len(sequence) - start) % 3
    if model.source is ModelSource.EXTERNAL:
        return ResolvedCds(model, reference.span, subsequence(sequence, start).decode(),
                           subsequence(sequence, end - 3).decode())

    # F3: CDS length must be a multiple of 3; trim at the end with a valid start, else at the start with a stop.
    modified = repair is not None or invalid_start or invalid_end
    stop_codons = stops_for(mitochondrial)
    remainder = (end - start) % 3
    if remainder:
        modified = True
        if subsequence(sequence, start).upper() in STARTS:
            end -= remainder
        elif end < len(sequence) and subsequence(sequence, end - 3).upper() in stop_codons:
            start += remainder
        else:
            return None

    # F4: cut at in-frame stops. F5: find start and stop, extending into the genome when the CDS reaches an end.
    codons = CodonPositions(sequence, mitochondrial)
    stop = codons.first_stop(start, end - 3)
    if stop is not None and stop > 0:
        end = stop + 3
    fixed_start, fixed_end = codons.fix(sequence, start, end, mitochondrial, extend_start=True)
    before, after = coordinates.flanks(genome, TERMINAL_FLANK)
    if len(before) == len(after) == TERMINAL_FLANK and (
        fixed_end - fixed_start < original_length * MIN_ALIGNMENT_FRACTION
        or subsequence(sequence, fixed_start).upper() not in STARTS
        or subsequence(sequence, fixed_end - 3).upper() not in stop_codons
    ):
        fixed_start, fixed_end, before, after = extend_cds(sequence, before, after, start, end, mitochondrial,
                                                           donor, acceptor)
        if before or after:
            model = _adjusted_exons(model, before, after)
            sequence = before + sequence + after
    # F6: the CDS must keep most of the aligned protein length.
    length = fixed_end - fixed_start
    if length < original_length * MIN_ALIGNMENT_FRACTION:
        return None
    region = model.coordinates.genomic(fixed_start, fixed_end, reference.span)
    if model.original_span.start > region.end or model.original_span.end < region.start:
        return None
    # F7: start and stop both present (--partial: at least one).
    first = subsequence(sequence, fixed_start)
    last = subsequence(sequence, fixed_end - 3)
    valid_ends = int(first.upper() in STARTS) + int(last.upper() in stop_codons)
    if valid_ends < (1 if partial else 2):
        return None
    # F8: a weak match whose CDS changed must still cover most of the transcript.
    if (model.chosen.class_code not in STRONG_MATCH_CLASSES and modified
            and length < MIN_ALIGNMENT_FRACTION * len(sequence)):
        return None
    return ResolvedCds(model, region, first.decode() if first.upper() in STARTS else "MISSING",
                       last.decode() if last.upper() in stop_codons else "MISSING")
