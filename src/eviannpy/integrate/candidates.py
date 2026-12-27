"""Which CDS each transcript carries when external CDSs are given.

gffcompare gives each transcript one best CDS reference. With external CDSs that reference is often an external
CDS that EviAnn will not use (upstream issue #6), and the protein the transcript matched without externals is then
forgotten (#7). Here each transcript keeps every candidate trmap found, and the choice is made by an ordered list of
rules, ``SELECTION_RULES``: the first rule that returns a match wins. To change the policy, add, remove or reorder
rules; each rule is a small function of the transcript, its best match and its best match without externals.

A transcript that keeps an external CDS also consumes the proteins that supported it (``consumed_proteins``), so
those proteins are not emitted again as protein-only models.
"""

from collections.abc import Callable
from dataclasses import dataclass, replace
from pathlib import Path

from ..heuristics import CODING_CLASSES, EXTERNAL_ACCEPTED_CLASSES
from ..io.annotation import Feature, read_features, write_lines
from ..model import Interval, ModelSource, Origin, is_external, is_transcript_cds, reference_origin


@dataclass(frozen=True)
class CdsCandidate:
    """A CDS that overlaps a transcript, from trmap."""

    reference_id: str
    origin: Origin
    class_code: str
    chain: tuple[Interval, ...]
    shared_junctions: int
    overlap: int


@dataclass(frozen=True)
class Transcript:
    """A transcript and every CDS it could carry."""

    id: str
    candidates: tuple[CdsCandidate, ...]


@dataclass(frozen=True)
class Match:
    """A transcript's CDS reference and its gffcompare class code. ``reference`` is None without a match."""

    reference: str | None
    class_code: str

    @property
    def coding(self) -> bool:
        return self.class_code in CODING_CLASSES

    @property
    def external(self) -> bool:
        return is_external(self.reference)


NO_MATCH = Match(None, "u")


@dataclass(frozen=True)
class Selection:
    match: Match
    consumed: frozenset[str] = frozenset()


Rule = Callable[[Transcript, Match, Match], Match | None]


def _ranked(candidates, key) -> CdsCandidate | None:
    candidates = list(candidates)
    return min(candidates, key=key) if candidates else None


# ---- selection rules, in order -------------------------------------------------------------------------------

def keep_evidence_match(transcript: Transcript, best: Match, protein_best: Match) -> Match | None:
    """A match to a protein, transcript ORF or SNAP model is used as gffcompare chose it."""
    return None if best.external else best


def keep_accepted_external(transcript: Transcript, best: Match, protein_best: Match) -> Match | None:
    """An external CDS is used when it matches with = or k."""
    return best if best.class_code in EXTERNAL_ACCEPTED_CLASSES else None


def other_accepted_external(transcript: Transcript, best: Match, protein_best: Match) -> Match | None:
    """Another external CDS on the transcript that matches with = or k (= first, then shared junctions, overlap)."""
    choice = _ranked(
        (c for c in transcript.candidates if c.origin == Origin.EXTERNAL and c.class_code in EXTERNAL_ACCEPTED_CLASSES),
        key=lambda c: (c.class_code != "=", -c.shared_junctions, -c.overlap, c.reference_id),
    )
    return None if choice is None else Match(choice.reference_id, choice.class_code)


def protein_match_without_externals(transcript: Transcript, best: Match, protein_best: Match) -> Match | None:
    """The match gffcompare finds when the external CDSs are left out (the fix for #6)."""
    return protein_best if protein_best.reference and protein_best.coding else None


def best_evidence_candidate(transcript: Transcript, best: Match, protein_best: Match) -> Match | None:
    """Any other coding candidate that is not external (by class, then shared junctions, overlap)."""
    choice = _ranked(
        (c for c in transcript.candidates if c.origin != Origin.EXTERNAL and c.class_code in CODING_CLASSES),
        key=lambda c: (CODING_CLASSES.index(c.class_code), -c.shared_junctions, -c.overlap, c.reference_id),
    )
    return None if choice is None else Match(choice.reference_id, choice.class_code)


def no_coding_match(transcript: Transcript, best: Match, protein_best: Match) -> Match:
    """Nothing coding is left: the transcript takes its non-coding result without externals."""
    return protein_best


SELECTION_RULES: tuple[Rule, ...] = (
    keep_evidence_match,
    keep_accepted_external,
    other_accepted_external,
    protein_match_without_externals,
    best_evidence_candidate,
    no_coding_match,
)


def consumed_proteins(transcript: Transcript, external: Match, protein_best: Match) -> frozenset[str]:
    """Proteins used up by a transcript that carries an external CDS.

    These are the protein match without externals, when it is a protein, and every protein candidate with the
    same CDS chain as the external CDS or as that protein match.
    """
    pool = {candidate.reference_id: candidate for candidate in transcript.candidates}
    support = pool.get(protein_best.reference)
    chains = {pool[external.reference].chain} if external.reference in pool else set()
    if support is not None and support.origin == Origin.PROTEIN and protein_best.coding:
        chains.add(support.chain)
    consumed = {
        candidate.reference_id for candidate in transcript.candidates
        if candidate.origin == Origin.PROTEIN and candidate.class_code in CODING_CLASSES and candidate.chain in chains
    }
    if (protein_best.reference and not is_transcript_cds(protein_best.reference) and protein_best.coding
            and (support is None or support.origin == Origin.PROTEIN)):
        consumed.add(protein_best.reference)
    return frozenset(consumed)


def select(transcript: Transcript, best: Match, protein_best: Match,
           rules: tuple[Rule, ...] = SELECTION_RULES) -> Selection:
    """Apply the rules in order; the first match wins."""
    match = next(chosen for rule in rules if (chosen := rule(transcript, best, protein_best)) is not None)
    if not match.external:
        return Selection(match)
    return Selection(match, consumed_proteins(transcript, match, protein_best))


# ---- reading candidates and rewriting the gffcompare result ---------------------------------------------------

def _chain(encoded: str) -> tuple[Interval, ...]:
    return tuple(Interval(*map(int, exon.split("-"))) for exon in encoded.split(","))


def _junctions(chain: tuple[Interval, ...]) -> set[tuple[int, int]]:
    return {(left.end, right.start) for left, right in zip(chain, chain[1:])}


def read_candidates(path: Path) -> dict[str, Transcript]:
    """Every CDS candidate trmap reports for each transcript. Blocks for the same transcript are merged."""
    transcripts = {}
    tid = None

    def save_group():
        previous = transcripts.get(tid)
        if previous is None:
            transcripts[tid] = Transcript(tid, tuple(candidates))
        else:
            pool = {candidate.reference_id: candidate for candidate in candidates}
            pool.update((candidate.reference_id, candidate) for candidate in previous.candidates)
            transcripts[tid] = replace(previous, candidates=tuple(pool.values()))

    with path.open() as matches:
        for line in matches:
            if line.startswith(">"):
                if tid is not None:
                    save_group()
                tid, _, _, blocks = line[1:].split()
                exons = _chain(blocks)
                junctions = _junctions(exons)
                candidates = []
                continue
            code, _, _, start, end, reference, blocks = line.split()
            chain = _chain(blocks)
            overlap = max(0, min(exons[-1].end, int(end)) - max(exons[0].start, int(start)) + 1)
            candidates.append(CdsCandidate(reference, reference_origin(reference), code, chain,
                                           len(junctions & _junctions(chain)), overlap))
    if tid is not None:
        save_group()
    return transcripts


def apply_candidates(
    annotated: Path, nonexternal: Path, matches: Path, names: dict[str, str],
    output: Path,
) -> dict[str, frozenset[str]]:
    """Rewrite the external best matches in a gffcompare result with ``select``.

    Returns, for each StringTie transcript (by original name) that keeps an external CDS, the proteins it consumes.
    """
    transcripts = read_candidates(matches)
    without_externals = {
        attrs["transcript_id"]: Match(attrs.get("cmp_ref"), attrs["class_code"])
        for row in read_features(nonexternal) if row.kind == "transcript"
        for attrs in [row.attrs]
    }
    consumed = {}

    def selected_rows():
        for row in read_features(annotated):
            attrs = row.attrs
            if row.kind != "transcript" or not is_external(attrs.get("cmp_ref")):
                yield row
                continue
            tid = attrs.get("transcript_id")
            transcript = transcripts.get(tid, Transcript(tid, ()))
            best = Match(attrs["cmp_ref"], attrs["class_code"])
            selection = select(transcript, best, without_externals.get(tid, NO_MATCH))
            if selection.consumed and row.source == ModelSource.ASSEMBLED:
                consumed[names.get(tid, tid)] = selection.consumed
            if selection.match == best:
                yield row
                continue
            yield _with_match(row, selection.match)

    write_lines(output, selected_rows())
    return consumed


def _with_match(row: Feature, match: Match) -> Feature:
    attrs = row.attrs
    if match.reference is None:
        attrs.pop("cmp_ref", None)
    else:
        attrs["cmp_ref"] = match.reference
    attrs["class_code"] = match.class_code
    return replace(row, annotation=" ".join(f'{key} "{value}";' for key, value in attrs.items()))
