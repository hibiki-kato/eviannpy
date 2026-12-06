"""Compare annotation content across EviAnn and eviannpy stage outputs."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass
import json
from pathlib import Path

from eviannpy.io.annotation import TRANSCRIPT_TYPES, read_features


_ATTRIBUTES = (
    "evidence_protein_id", "evidence_transcript_id", "class", "class_code", "cmp_ref",
    "start_codon", "stop_codon", "evidence", "gene_biotype", "pseudo",
)
_REFERENCE_IDS = frozenset({"evidence_protein_id", "evidence_transcript_id", "cmp_ref"})


@dataclass(frozen=True)
class Model:
    kind: str
    id: str
    seqid: str
    strand: str
    exons: tuple
    cds: tuple
    attributes: tuple

    @property
    def location(self) -> tuple:
        return self.seqid, self.strand

    @property
    def key(self) -> tuple:
        return self.location, self.exons, self.cds, self.attributes


def load(path: Path, *, intermediate: bool = False,
         evidence_references: dict[str, dict[str, tuple]] | None = None) -> dict[str, list[Model]]:
    rows = {}
    genes = {}
    parents = {}
    segments = defaultdict(lambda: defaultdict(list))
    for row in read_features(path):
        attrs = row.attrs
        if row.kind == "gene" and "ID" in attrs:
            genes[attrs["ID"]] = row
        elif row.kind in TRANSCRIPT_TYPES:
            tid = attrs.get("ID") or attrs.get("transcript_id")
            if tid:
                rows[tid] = row
                parents[tid] = attrs.get("Parent") or attrs.get("gene_id") or tid
        elif row.kind in {"exon", "CDS", "cds"}:
            owner = attrs.get("Parent") or attrs.get("transcript_id") or ""
            for parent in owner.split(","):
                if parent:
                    kind = "exon" if row.kind == "exon" else "CDS"
                    segments[parent][kind].append((row.start, row.end))

    for owner in segments.keys() - rows.keys():
        if owner in genes:
            rows[owner] = genes[owner]
            parents[owner] = owner
    models = {"transcript": [], "cds": [], "gene": []}
    members = defaultdict(list)
    for tid, row in rows.items():
        exons = tuple(sorted(set(segments[tid]["exon"]))) or ((row.start, row.end),)
        cds = tuple(sorted(set(segments[tid]["CDS"])))
        attrs = row.attrs
        payload = _payload(attrs, intermediate, evidence_references)
        models["transcript"].append(Model("transcript", tid, row.seqid, row.strand, exons, cds, payload))
        members[parents[tid]].append(models["transcript"][-1])
        if cds:
            models["cds"].append(Model("cds", tid, row.seqid, row.strand, (), cds, payload))
    for gene, transcripts in members.items():
        entry = genes.get(gene)
        attrs = entry.attrs if entry else {}
        # Cluster identifiers vary between runs. The set of member chains is stable.
        location = transcripts[0].location
        exons = tuple(sorted({tx.exons for tx in transcripts}))
        cds = tuple(sorted({tx.cds for tx in transcripts if tx.cds}))
        payload = _payload(attrs, intermediate)
        models["gene"].append(Model("gene", gene, *location, exons, cds, payload))
    for gene in genes.keys() - members.keys():
        row = genes[gene]
        models["gene"].append(Model("gene", gene, row.seqid, row.strand, (((row.start, row.end),),), (), ()))
    return models


def _payload(attrs: dict[str, str], intermediate: bool,
             references: dict[str, dict[str, tuple]] | None = None) -> tuple:
    references = references or {}
    return tuple((key, references[key].get(attrs[key], attrs[key]) if key in references else attrs[key])
                 for key in _ATTRIBUTES
                 if key in attrs and not (intermediate and key in _REFERENCE_IDS))


def unique(models: list[Model], other: list[Model]) -> list[Model]:
    remaining = Counter(model.key for model in other)
    unique_models = []
    for model in models:
        if remaining[model.key]:
            remaining[model.key] -= 1
        else:
            unique_models.append(model)
    return unique_models


class RefSeq:
    def __init__(self, models: dict[str, list[Model]]):
        self.exons = {(m.location, m.exons) for m in models["transcript"]}
        self.cds = {(m.location, m.cds) for m in models["cds"]}
        self.genes = {(m.location, m.exons, m.cds) for m in models["gene"]}

    def match(self, model: Model) -> bool:
        if model.kind == "gene":
            return (model.location, model.exons, model.cds) in self.genes
        if model.kind == "cds":
            return (model.location, model.cds) in self.cds
        return (model.location, model.exons) in self.exons


def compare(upstream: Path, port: Path, reference: RefSeq | None, *, intermediate: bool = False) -> list[dict]:
    a, b = load(upstream, intermediate=intermediate), load(port, intermediate=intermediate)
    details = []
    for kind in ("gene", "transcript", "cds"):
        left = unique(a[kind], b[kind])
        right = unique(b[kind], a[kind])
        print(f"  {kind:10} total {len(a[kind]):5} / {len(b[kind]):5}; only {len(left):4} / {len(right):4}", end="")
        if reference:
            print(f"; exact RefSeq {sum(map(reference.match, left))} / {sum(map(reference.match, right))}", end="")
        print()
        for side, models in (("upstream", left), ("eviannpy", right)):
            details.extend({"side": side, **asdict(model),
                            "refseq_exact": reference.match(model) if reference else None} for model in models)
    return details


def main() -> None:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("upstream", type=Path)
    parser.add_argument("eviannpy", type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--details", type=Path)
    parser.add_argument("--intermediate", action="store_true", help="Ignore ID-valued cross-references")
    args = parser.parse_args()
    reference = RefSeq(load(args.reference)) if args.reference else None
    print(f"{args.upstream.name} vs {args.eviannpy.name} (upstream / eviannpy)")
    details = compare(args.upstream, args.eviannpy, reference, intermediate=args.intermediate)
    if args.details:
        args.details.write_text(json.dumps(details, indent=2) + "\n")


if __name__ == "__main__":
    main()
