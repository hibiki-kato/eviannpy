from collections import defaultdict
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
    with path.open() as matches:
        for line in matches:
            if line.startswith(">"):
                if tid is not None:
                    transcripts[tid] = Transcript(tid, seqid, strand, "", exons, None, tuple(candidates))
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
            overlap = max(0, min(exons[-1].end, int(end)) - max(exons[0].start, int(start)) + 1)
            candidates.append(CdsCandidate(reference, origin, code, chain, len(junctions & _junctions(chain)), overlap))
    if tid is not None:
        transcripts[tid] = Transcript(tid, seqid, strand, "", exons, None, tuple(candidates))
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
        return with_proteins, frozenset()

    support = pool.get(fallback)
    if support is None or support.origin != "protein" or fallback_code not in _CODING_CLASSES:
        return primary, frozenset()
    used = {
        candidate.reference_id for candidate in transcript.candidates
        if candidate.origin == "protein"
        and candidate.class_code in _CODING_CLASSES
        and candidate.chain == support.chain
    }
    return primary, frozenset(used | {support.reference_id})


def apply_candidates(
    annotated: Path, nonexternal: Path, matches: Path, names: dict[str, str],
    output: Path,
) -> dict[str, frozenset[str]]:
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
    return supporting


def suppress_used_proteins(path: Path, supporting: dict[str, frozenset[str]]) -> int:
    """Use only the support of transcripts the coding kernel actually emitted."""
    rows = list(read_features(path))
    used = set()
    for row in rows:
        if row.kind == "mRNA" and row.attrs.get("evidence") == "complete":
            used.update(supporting.get(row.attrs.get("evidence_transcript_id"), ()))
    removed = {
        row.attrs["ID"] for row in rows if row.kind == "mRNA"
        and row.attrs.get("evidence") == "protein_only"
        and row.attrs.get("evidence_transcript_id") in used
    }
    if not removed:
        return 0
    kept_by_gene = defaultdict(list)
    for row in rows:
        if row.kind == "mRNA" and row.attrs["ID"] not in removed:
            kept_by_gene[row.attrs["Parent"]].append(row)

    def kept_rows():
        for row in rows:
            a = row.attrs
            if row.kind == "gene":
                retained = kept_by_gene[a["ID"]]
                if retained:
                    yield replace(row, start=min(tx.start for tx in retained), end=max(tx.end for tx in retained))
            elif a.get("ID") not in removed and a.get("Parent") not in removed:
                yield row

    headers = [line.rstrip("\r\n") for line in path.read_text().splitlines() if line.startswith("#")]
    write_lines(path, (*headers, *kept_rows()))
    return len(removed)
