from collections.abc import Iterable
from dataclasses import replace
from pathlib import Path

from ..heuristics import (PROTEIN_END_SEARCH, PROTEIN_FLOOR_CAP, PROTEIN_SCORE_MARGIN, PROTEIN_TIE_RATIO,
                          PROTEIN_TIE_WIDENING)
from ..io.annotation import Feature, read_features
from ..model import is_external
from .coding import STARTS, reverse_complement, stops_for, subsequence


def _terminal_candidates(row: Feature, sequence: bytes, start: bool):
    offsets = PROTEIN_END_SEARCH
    if (row.strand == "+") == start:
        for step in offsets:
            codon = subsequence(sequence, row.start - 1 - step).upper()
            yield codon if row.strand == "+" else reverse_complement(codon)
    else:
        for step in offsets:
            codon = subsequence(sequence, row.end - 3 + step).upper()
            yield codon if row.strand == "+" else reverse_complement(codon)


def _preferred(scores: list[tuple[float, str, str]], threshold: float, secondary: float) -> set[str]:
    retained = set()
    highest = {}
    for score, locus, reference in scores:
        if score < threshold or is_external(reference):
            continue
        if locus not in highest or score > highest[locus] * secondary:
            highest.setdefault(locus, score)
            retained.add(reference)
    return retained


def filter_proteins(genome: dict[str, bytes], source: Path, copies: dict[str, int],
                    coding: Path, mito: set[str], clustered: Iterable[Feature]):
    rows = list(read_features(source))
    similarity = {}
    for row in rows:
        if row.kind == "gene":
            attrs = row.attrs
            if {"identity", "similarity"} <= attrs.keys():
                similarity[attrs["ID"]] = (float(attrs["identity"]) + float(attrs["similarity"])) / 2
    complete = sum(row.attrs.get("evidence") == "complete" for row in read_features(coding) if row.kind == "mRNA")
    scores = []
    chains = {}
    for row in clustered:
        attrs = row.attrs
        if row.kind != "gene" or not {"locus", "CDSphase"} <= attrs.keys():
            continue
        reference = attrs["ID"]
        chains[reference] = (row.seqid, row.strand, attrs["exons"])
        mitochondrial = row.seqid in mito
        count = copies.get(reference, int(mitochondrial))
        if not count:
            continue
        sequence = genome[row.seqid]
        start = any(codon in STARTS for codon in _terminal_candidates(row, sequence, True))
        stop_set = stops_for(mitochondrial)
        stop = any(codon in stop_set for codon in _terminal_candidates(row, sequence, False))
        if start and stop:
            score = 100 - (100 - similarity.get(reference, 0)) / count
            scores.append((score, attrs["locus"], reference))
    scores.sort(key=lambda record: record[0], reverse=True)
    # UP3: floor = median - margin, no floor when that is above the cap.
    floor = scores[(len(scores) - 1) // 2][0] - PROTEIN_SCORE_MARGIN if scores else -PROTEIN_SCORE_MARGIN
    yield f"# score_thresh={floor:.15g}"
    floor = 0 if floor > PROTEIN_FLOOR_CAP else floor
    yield f"# score_thresh={floor:.15g}"
    first = _preferred(scores, floor, PROTEIN_TIE_RATIO)
    selected = _preferred(scores, floor + PROTEIN_SCORE_MARGIN,
                          PROTEIN_TIE_RATIO - len(first) / (complete + 1) / PROTEIN_TIE_WIDENING)
    used = set()
    active = False
    label = ""
    for row in rows:
        if row.kind == "gene":
            reference = row.attrs["ID"]
            external = is_external(reference)
            label = "EviAnnE" if external else "EviAnnP"
            chain = chains.get(reference)
            active = (reference in selected or external) and chain not in used
            if active:
                used.add(chain)
            row = replace(row, kind="transcript")
        if active:
            yield replace(row, source=label)
