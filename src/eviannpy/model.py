from dataclasses import dataclass


@dataclass(frozen=True)
class Interval:
    """A closed, 1-based interval in genomic coordinates."""

    start: int
    end: int

    def oriented(self, strand: str) -> tuple[int, int]:
        if strand == "-":
            return -self.end, -self.start
        return self.start, self.end


@dataclass(frozen=True)
class CdsCandidate:
    reference_id: str
    origin: str
    class_code: str
    chain: tuple[Interval, ...]
    shared_junctions: int
    overlap: int


@dataclass(frozen=True)
class Transcript:
    id: str
    seqid: str
    strand: str
    source: str
    exons: tuple[Interval, ...]
    tpm: float | None
    candidates: tuple[CdsCandidate, ...]
