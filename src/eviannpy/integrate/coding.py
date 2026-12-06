from bisect import bisect_left, bisect_right
from dataclasses import dataclass

import numpy as np

from ..model import Interval


STARTS = frozenset({b"ATG"})
NUCLEAR_STOPS = frozenset({b"TAA", b"TAG", b"TGA"})
MITOCHONDRIAL_STOPS = frozenset({b"AGA", b"AGG", b"TAA", b"TAG"})
MIN_ALIGNMENT_FRACTION = 0.75
_COMPLEMENT = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
_BASES = bytes(b"ACGT".find(bytes([base]).upper()) % 5 for base in range(256))


def _index(codon: bytes) -> int:
    a, b, c = codon.translate(_BASES)
    return a * 16 + b * 4 + c


def _codon_table(codons: frozenset[bytes]) -> np.ndarray:
    table = np.zeros(65, dtype=bool)
    table[[_index(codon) for codon in codons]] = True
    return table


_START_TABLE = _codon_table(STARTS)
_STOP_TABLES = (_codon_table(NUCLEAR_STOPS), _codon_table(MITOCHONDRIAL_STOPS))


def reverse_complement(sequence: bytes) -> bytes:
    return sequence.translate(_COMPLEMENT)[::-1]


def stops_for(mitochondrial: bool) -> frozenset[bytes]:
    return MITOCHONDRIAL_STOPS if mitochondrial else NUCLEAR_STOPS


def outside_transcript(start: int, end: int, length: int) -> tuple[bool, bool]:
    return not 0 <= start <= length, not 0 <= end <= length


def subsequence(sequence: bytes, start: int, length: int = 3) -> bytes:
    if start < 0:
        start = max(0, len(sequence) + start)
    return sequence[start:start + length]


@dataclass(frozen=True)
class ExonicCoordinates:
    exons: tuple[Interval, ...]
    strand: str

    def oriented(self):
        exons = reversed(self.exons) if self.strand == "-" else self.exons
        return (exon.oriented(self.strand) for exon in exons)

    def sequence(self, genome: bytes) -> bytes:
        sequence = b"".join(genome[exon.start - 1:exon.end] for exon in self.exons)
        return reverse_complement(sequence) if self.strand == "-" else sequence

    def flanks(self, genome: bytes, length: int) -> tuple[bytes, bytes]:
        left, right = self.exons[0].start - 1, self.exons[-1].end
        before = genome[left - length:left] if left >= length else b""
        after = genome[right:right + length] if right < len(genome) - length else b""
        if self.strand == "-":
            return reverse_complement(after), reverse_complement(before)
        return before, after

    def with_flanks(self, before: int, after: int) -> "ExonicCoordinates":
        left, right = (after, before) if self.strand == "-" else (before, after)
        intervals = list(self.exons)
        intervals[0] = Interval(intervals[0].start - left, intervals[0].end)
        intervals[-1] = Interval(intervals[-1].start, intervals[-1].end + right)
        return ExonicCoordinates(tuple(intervals), self.strand)

    def offset(self, genomic_start: int) -> int:
        position = -genomic_start if self.strand == "-" else genomic_start
        offset = 0
        previous_end = None
        for start, end in self.oriented():
            if start <= position <= end:
                return offset + position - start
            if position < start and (previous_end is not None and position > previous_end
                                     or previous_end is None and self.strand == "+"):
                return offset + position - start - 1
            offset += end - start + 1
            previous_end = end
        return offset

    def genomic(self, start: int, end: int, fallback: Interval) -> Interval:
        start_position = fallback.end if self.strand == "-" else fallback.start
        end_position = fallback.start if self.strand == "-" else fallback.end
        covered = 0
        found_start = False
        for exon_begin, exon_end in self.oriented():
            width = exon_end - exon_begin + 1
            if not found_start and covered + width > start:
                start_position = abs(exon_begin + start - covered)
                found_start = True
            if covered + width >= end:
                end_position = abs(exon_begin + end - covered - 1)
                break
            covered += width
        return Interval(min(start_position, end_position), max(start_position, end_position))


class CodonPositions:
    def __init__(self, sequence: bytes, mitochondrial: bool):
        bases = np.frombuffer(sequence.translate(_BASES), dtype=np.uint8)
        a, b, c = bases[:-2], bases[1:-1], bases[2:]
        code = a * 16 + b * 4 + c
        code[(a == 4) | (b == 4) | (c == 4)] = 64
        self.starts = tuple(np.flatnonzero(_START_TABLE[code[frame::3]]) * 3 + frame for frame in range(3))
        stop_table = _STOP_TABLES[mitochondrial]
        self.stops = tuple(np.flatnonzero(stop_table[code[frame::3]]) * 3 + frame for frame in range(3))

    def first_stop(self, start: int, end: int) -> int | None:
        stops = self.stops[start % 3]
        pos = bisect_left(stops, start)
        return int(stops[pos]) if pos < len(stops) and stops[pos] < end else None

    def _earliest_start(self, maximum: int) -> int | None:
        starts, stops = self.starts[maximum % 3], self.stops[maximum % 3]
        last = bisect_right(stops, maximum)
        index = bisect_right(starts, stops[last - 1]) if last else 0
        return int(starts[index]) if index < len(starts) and starts[index] <= maximum else None

    def fix(self, sequence: bytes, start: int, end: int, mitochondrial: bool, *, extend_start: bool) -> tuple[int, int]:
        valid_start = subsequence(sequence, start).upper() in STARTS
        valid_stop = subsequence(sequence, end - 3).upper() in stops_for(mitochondrial)
        if valid_start and not valid_stop:
            stop = self.first_stop(start + 3, len(sequence) - 2)
            end = stop + 3 if stop is not None else end
        if valid_start:
            upstream = self._earliest_start(start - 3) if extend_start else None
            return (start if upstream is None else upstream), end
        if valid_stop:
            upstream = self._earliest_start(end - 6)
            return (start if upstream is None else upstream), end
        upstream = self._earliest_start(start)
        if upstream is not None:
            start = upstream
        else:
            positions = self.starts[start % 3]
            index = bisect_right(positions, start)
            stop = self.first_stop(start + 3, end - 3)
            limit = end - 3 if stop is None else stop
            if index < len(positions) and positions[index] < limit:
                start = int(positions[index])
        stop = self.first_stop(start + 3, len(sequence) - 2)
        return start, (end if stop is None else stop + 3)


def _blocks_extension(extension: bytes, context: bytes, matrix: np.ndarray | None,
                      *, downstream: bytes | None = None) -> bool:
    if matrix is None:
        return False
    width = len(matrix)
    extension = extension.upper()
    donor = downstream is not None
    site, begin, end = (b"GT", 0, len(extension) - 3) if donor else (b"AG", 3, len(extension) - 2)
    for position in range(begin, end):
        if extension[position:position + 2] != site:
            continue
        if downstream is not None:
            start = len(context) + position - 3
            window = context + downstream
            window = window[start:start + width].ljust(width, b"N")
        else:
            offset = position - width + 5
            window = (extension + context)[max(0, offset):position + 5].rjust(width, b"N")
        encoded = np.frombuffer(window.upper().translate(_BASES), dtype=np.uint8)
        score = np.add.accumulate(matrix[np.arange(width), encoded])[-1]
        if score > (3 if donor else 4):
            return True
    return False


def extend_cds(sequence: bytes, before: bytes, after: bytes, start: int, end: int, mitochondrial: bool,
               donor: np.ndarray | None, acceptor: np.ndarray | None) -> tuple[int, int, bytes, bytes]:
    padding = len(before)
    combined = before + sequence + after
    new_start, new_end = CodonPositions(combined, mitochondrial).fix(
        combined, start + padding, end + padding, mitochondrial, extend_start=True,
    )
    added_before = b""
    if subsequence(sequence, start).upper() not in STARTS:
        if new_start >= padding:
            start = new_start - padding
        else:
            proposed = before[new_start:]
            if not _blocks_extension(proposed, sequence, acceptor):
                added_before = proposed
                start = 0
    end += len(added_before)
    added_after = b""
    if subsequence(sequence, end - len(added_before) - 3).upper() not in stops_for(mitochondrial):
        relative_end = new_end - padding
        if relative_end < len(sequence):
            end = relative_end + len(added_before)
        else:
            proposed = after[:relative_end - len(sequence)]
            if not _blocks_extension(proposed, sequence, donor, downstream=after):
                added_after = proposed
                end = relative_end + len(added_before)
    return start, end, added_before, added_after
