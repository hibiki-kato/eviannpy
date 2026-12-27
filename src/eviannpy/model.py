from dataclasses import dataclass
from enum import StrEnum


# Identifier conventions shared by every stage. EviAnn encodes where a model came from in its identifiers, so all
# checks on these prefixes and suffixes go through the helpers below.
EXTERNAL_SUFFIX = "_EXTERNAL"
ASSEMBLED_PREFIXES = ("MSTRG", "STRG")
TRANSCRIPT_CDS_PREFIX = "XLOC_"
SNAP_MARKER = "-snap."


def is_external(identifier: str | None) -> bool:
    """True for external CDSs given with -c (tagged when proteins are given too)."""
    return bool(identifier) and identifier.endswith(EXTERNAL_SUFFIX)


def is_assembled(identifier: str) -> bool:
    """True for StringTie transcripts (MSTRG/STRG names)."""
    return identifier.startswith(ASSEMBLED_PREFIXES)


def is_transcript_cds(identifier: str | None) -> bool:
    """True for CDSs predicted on a transcript without protein support (TransDecoder ORFs, XLOC_ ids)."""
    return bool(identifier) and identifier.startswith(TRANSCRIPT_CDS_PREFIX)


class ModelSource(StrEnum):
    """What a transcript model was built from. The value is the model's GFF source column."""

    ASSEMBLED = "StringTie"
    PROTEIN = "EviAnnP"  # a protein alignment used as a transcript of its own ("protein-only")
    EXTERNAL = "EviAnnE"  # an external CDS used as a transcript of its own
    # A single-exon piece split off a readthrough transcript. As in upstream, it never gets a CDS in the output.
    READTHROUGH_PIECE = "EviAnn"


class Origin(StrEnum):
    """The evidence behind a CDS reference."""

    PROTEIN = "protein"
    EXTERNAL = "external"
    TRANSCRIPT = "transcript"
    ABINITIO = "abinitio"


def reference_origin(reference_id: str, alignment_source: str | None = None) -> Origin:
    """Classify a CDS reference. The alignment's GFF source, when known, identifies SNAP predictions."""
    if is_external(reference_id):
        return Origin.EXTERNAL
    if is_transcript_cds(reference_id):
        return Origin.TRANSCRIPT
    if alignment_source is None:
        snap = SNAP_MARKER in reference_id
    else:
        snap = alignment_source == "SNAP"
    return Origin.ABINITIO if snap else Origin.PROTEIN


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
    origin: Origin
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
