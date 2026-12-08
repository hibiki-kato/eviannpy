from collections import defaultdict
from collections.abc import Iterable, Iterator
from pathlib import Path
import math

from ..heuristics import (ABUNDANCE_CLASS_FACTOR, ABUNDANCE_DEFAULT_FACTOR, ABUNDANCE_EXPONENT,
                          ABUNDANCE_EXPONENT_NO_PROTEIN, NONCODING_CLASSES, PARTIAL_MATCH_FLANK)
from ..io.annotation import Feature, features, read_features
from ..model import is_assembled


def filter_by_class(annotation: Path, alignments: Path) -> Iterator[Feature]:
    bounds = {}
    for row in read_features(alignments):
        if row.kind == "gene":
            reference = row.attrs["ID"]
            if reference in bounds:
                raise ValueError(f"Duplicate alignment reference {reference!r} in {alignments}")
            bounds[reference] = row.start, row.end

    keep = False
    for row in read_features(annotation):
        if row.kind == "transcript":
            attributes = row.attrs
            code = attributes.get("class_code")
            reference = attributes.get("cmp_ref")
            start, end = bounds.get(reference, (0, 0))
            # CF: = and k are believable; j, m and n only when the CDS stays near the transcript.
            keep = code in NONCODING_CLASSES or code in {"k", "="} or (
                code in {"n", "j", "m"} and start > row.start - PARTIAL_MATCH_FLANK
                and end < row.end + PARTIAL_MATCH_FLANK
            )
            if keep and code != "u" and reference not in bounds:
                raise ValueError(f"Reference {reference!r} is missing for {attributes.get('transcript_id')}")
        if keep:
            yield row


def filter_by_abundance(rows: Iterable[Feature], coding: Path) -> Iterator[str]:
    complete = {
        value
        for row in read_features(coding)
        if (value := row.attrs.get("evidence_transcript_id")) and value.count(":") == 2
        and "start_codon" in row.attrs
    }
    groups = defaultdict(list)
    for row in rows:
        if row.kind != "transcript":
            continue
        attrs = row.attrs
        tid = attrs["transcript_id"]
        if not is_assembled(tid):
            yield tid
            continue
        code = attrs.get("class_code")
        locus = attrs.get("gene_id", "")
        if code in NONCODING_CLASSES:
            reference = "u"
        else:
            reference = attrs.get("cmp_ref")
            if code is None or reference is None or not locus:
                continue
            if tid in complete and code not in {"k", "j", "="}:
                code = "p"
        _, count, tpm = tid.split(":", 2)
        score = float(count) * math.log(float(tpm) + 1) * ABUNDANCE_CLASS_FACTOR.get(code, ABUNDANCE_DEFAULT_FACTOR)
        groups[locus, reference].append((tid, score))
    for (_, reference), candidates in groups.items():
        ranked = sorted(candidates, key=lambda candidate: candidate[1], reverse=True)
        no_protein = reference.split(":", 1)[0] == "u"
        threshold = ranked[0][1] ** (ABUNDANCE_EXPONENT_NO_PROTEIN if no_protein else ABUNDANCE_EXPONENT)
        for tid, score in ranked:
            if score >= threshold:
                yield tid
