from dataclasses import replace
from pathlib import Path

from ..io.annotation import Feature, read_features, write_lines
from ..model import CdsCandidate, Interval, Transcript


_CODING_CLASSES = frozenset("=kjnm")


def _chain(encoded: str) -> tuple[Interval, ...]:
    return tuple(Interval(*map(int, exon.split("-"))) for exon in encoded.split(","))


def _junctions(chain: tuple[Interval, ...]) -> set[tuple[int, int]]:
    return {(left.end, right.start) for left, right in zip(chain, chain[1:])}


def read_candidates(path: Path) -> dict[str, Transcript]:
    transcripts = {}
    tid = None

    def save_group():
        previous = transcripts.get(tid)
        if previous is None:
            transcripts[tid] = Transcript(tid, seqid, strand, "", exons, None, tuple(candidates))
        else:
            pool = {candidate.reference_id: candidate for candidate in candidates}
            pool.update((candidate.reference_id, candidate) for candidate in previous.candidates)
            transcripts[tid] = replace(previous, candidates=tuple(pool.values()))

    with path.open() as matches:
        for line in matches:
            if line.startswith(">"):
                if tid is not None:
                    save_group()
                tid, location, strand, blocks = line[1:].split()
                seqid = location.rsplit(":", 1)[0]
                exons = _chain(blocks)
                junctions = _junctions(exons)
                candidates = []
                continue
            code, _, _, start, end, reference, blocks = line.split()
            chain = _chain(blocks)
            origin = "external" if reference.endswith("_EXTERNAL") else "protein"
            if reference.startswith("XLOC_"):
                origin = "transcript"
            elif "-snap." in reference:
                origin = "abinitio"
            overlap = max(0, min(exons[-1].end, int(end)) - max(exons[0].start, int(start)) + 1)
            candidates.append(CdsCandidate(reference, origin, code, chain, len(junctions & _junctions(chain)), overlap))
    if tid is not None:
        save_group()
    return transcripts


def select_candidates(
    transcript: Transcript, primary: tuple[str | None, str],
    with_proteins: tuple[str | None, str],
) -> tuple[tuple[str | None, str], frozenset[str]]:
    reference, code = primary
    if reference is None or not reference.endswith("_EXTERNAL"):
        return primary, frozenset()
    pool = {candidate.reference_id: candidate for candidate in transcript.candidates}
    fallback, fallback_code = with_proteins
    if code not in {"=", "k"}:
        eligible = [candidate for candidate in transcript.candidates
                    if candidate.origin == "external" and candidate.class_code in {"=", "k"}]
        if not eligible:
            if fallback and fallback_code in _CODING_CLASSES:
                return with_proteins, frozenset()
            eligible = [candidate for candidate in transcript.candidates
                        if candidate.origin != "external" and candidate.class_code in _CODING_CLASSES]
            if not eligible:
                return with_proteins, frozenset()
            class_order = "=kjmn"
            best = min(eligible, key=lambda candidate: (class_order.index(candidate.class_code),
                                                        -candidate.shared_junctions, -candidate.overlap,
                                                        candidate.reference_id))
            return (best.reference_id, best.class_code), frozenset()
        best = min(eligible, key=lambda candidate: (candidate.class_code != "=", -candidate.shared_junctions,
                                                    -candidate.overlap, candidate.reference_id))
        primary = best.reference_id, best.class_code

    external = pool.get(primary[0])
    support = pool.get(fallback)
    chains = {external.chain} if external is not None else set()
    if support is not None and support.origin == "protein" and fallback_code in _CODING_CLASSES:
        chains.add(support.chain)
    used = {
        candidate.reference_id for candidate in transcript.candidates
        if candidate.origin == "protein"
        and candidate.class_code in _CODING_CLASSES
        and candidate.chain in chains
    }
    if fallback and not fallback.startswith("XLOC_") and fallback_code in _CODING_CLASSES:
        if support is None or support.origin == "protein":
            used.add(fallback)
    return primary, frozenset(used)


def apply_candidates(
    annotated: Path, nonexternal: Path, matches: Path, names: dict[str, str],
    output: Path,
) -> tuple[dict[str, Transcript], dict[str, frozenset[str]]]:
    transcripts = read_candidates(matches)
    fallback = {
        attrs["transcript_id"]: (attrs.get("cmp_ref"), attrs["class_code"])
        for row in read_features(nonexternal) if row.kind == "transcript"
        for attrs in [row.attrs]
    }
    supporting = {}

    def selected_rows():
        for row in read_features(annotated):
            attrs = row.attrs
            tid = attrs.get("transcript_id")
            if row.kind != "transcript" or not (attrs.get("cmp_ref") or "").endswith("_EXTERNAL"):
                yield row
                continue
            tx = transcripts.get(tid, Transcript(tid, row.seqid, row.strand, row.source, (), None, ()))
            tx = replace(tx, source=row.source)
            primary = attrs["cmp_ref"], attrs["class_code"]
            (reference, code), supports = select_candidates(tx, primary, fallback.get(tid, (None, "u")))
            if supports and row.source == "StringTie":
                supporting[names.get(tid, tid)] = supports
            if (reference, code) == primary:
                yield row
                continue
            if reference is None:
                attrs.pop("cmp_ref", None)
            else:
                attrs["cmp_ref"] = reference
            attrs["class_code"] = code
            yield replace(row, annotation=" ".join(f'{key} "{value}";' for key, value in attrs.items()))

    write_lines(output, selected_rows())
    return transcripts, supporting
