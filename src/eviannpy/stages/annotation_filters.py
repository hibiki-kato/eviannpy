from collections import defaultdict
from collections.abc import Iterable, Iterator
from pathlib import Path
import math

from ..io.annotation import Feature, features, read_features


_CLASS_WEIGHT = {"=": 20, "k": 22, "j": 3, "q": 2}
_UNMATCHED_CLASSES = frozenset({"i", "y", "u", "o", "x"})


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
            keep = code in _UNMATCHED_CLASSES or code in {"k", "="} or (
                code in {"n", "j", "m"} and start > row.start - 300 and end < row.end + 300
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
        if not tid.startswith(("MSTRG", "STRG")):
            yield tid
            continue
        code = attrs.get("class_code")
        locus = attrs.get("gene_id", "")
        if code in _UNMATCHED_CLASSES:
            reference = "u"
        else:
            reference = attrs.get("cmp_ref")
            if code is None or reference is None or not locus:
                continue
            if tid in complete and code not in {"k", "j", "="}:
                code = "p"
        _, count, tpm = tid.split(":", 2)
        score = float(count) * math.log(float(tpm) + 1) * _CLASS_WEIGHT.get(code, 0.5)
        groups[locus, reference].append((tid, score))
    for (_, reference), candidates in groups.items():
        ranked = sorted(candidates, key=lambda candidate: candidate[1], reverse=True)
        threshold = ranked[0][1] ** (0.75 if reference.split(":", 1)[0] == "u" else 0.5)
        for tid, score in ranked:
            if score >= threshold:
                yield tid
