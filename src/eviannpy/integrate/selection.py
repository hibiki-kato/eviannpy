"""Which coding models are written.

Every rule that drops a whole model because another one already covers it is here:

1. ``is_redundant``, before a CDS is placed: the model lies inside another transcript.
2. ``select_coding_genes``, per locus in ``OUTPUT_ORDER``: its protein or its CDS is already written.
3. ``drop_consumed_protein_models``, only with external CDSs: a written transcript carries an external CDS that
   the model's protein supported.

A model that is dropped because its own CDS is not good enough is rejected in ``placement.resolve_cds`` instead.
"""

from dataclasses import dataclass, field, replace

from ..heuristics import CODING_CLASSES
from ..io.annotation import Feature
from ..model import Interval, ModelSource, is_assembled, is_transcript_cds
from .annotations import Model
from .placement import ResolvedCds


OUTPUT_ORDER = (ModelSource.ASSEMBLED, ModelSource.PROTEIN, ModelSource.EXTERNAL)


@dataclass
class LocusModels:
    """All models gffcompare put in one locus (XLOC), before any is selected. A coding model comes with its placed CDS,
    or None when it was rejected."""

    id: str
    coding: list[tuple[Model, ResolvedCds | None]] = field(default_factory=list)
    noncoding: list[Model] = field(default_factory=list)


@dataclass(frozen=True)
class CodingModel:
    """One mRNA of the annotation."""

    id: str
    cds: ResolvedCds
    transcript_name: str  # the evidence transcript, before gffcompare renamed it

    @property
    def source(self) -> ModelSource:
        return self.cds.model.source

    @property
    def reference(self) -> str:
        return self.cds.model.chosen.reference_id

    @property
    def span(self) -> Interval:
        header, region = self.cds.model.header, self.cds.region
        return Interval(min(header.start, region.start), max(header.end, region.end))

    @property
    def evidence(self) -> str:
        """The label in the output. A protein alignment used as a transcript is protein-only evidence only while
        it carries its own CDS."""
        if is_transcript_cds(self.reference):
            return "transcript_only"
        if self.source is ModelSource.PROTEIN and self.transcript_name == self.reference:
            return "protein_only"
        return "complete"


@dataclass(frozen=True)
class CodingGene:
    """The models of one locus that are written, and the gene line above them."""

    id: str
    first: Feature  # the locus's first model, written or not; the gene line copies its contig and strand
    span: Interval
    models: tuple[CodingModel, ...]


def output_key(first: Feature, start: int) -> tuple:
    """Genes are written in this order, and two genes with the same key replace each other."""
    return first.seqid, start, first.strand == "-"


def is_redundant(model: Model) -> bool:
    """A model contained in another transcript is dropped, except an external CDS, and a protein-only model
    inside a StringTie transcript."""
    if model.contained_in is None or model.source is ModelSource.EXTERNAL:
        return False
    return not (model.source is ModelSource.PROTEIN and is_assembled(model.contained_in))


def may_be_written(model: Model) -> bool:
    return (model.source in OUTPUT_ORDER and model.chosen.class_code in CODING_CLASSES
            and not is_redundant(model))


def select_coding_genes(loci: dict[str, LocusModels],
                        names: dict[str, str]) -> tuple[dict[tuple, CodingGene], set[str]]:
    """Per locus, StringTie models first, then protein-only, then external-only; within each = k j m n.

    A protein-only model is skipped when its protein is already used, and a protein-only or external model when
    its CDS exons are already written. Returns the genes by ``output_key`` and the CDS references used.
    """
    genes = {}
    used, chains = set(), set()
    for identity, locus in loci.items():
        if not locus.coding:
            continue
        first = locus.coding[0][0].header
        start, end = first.start, first.end
        models = []
        placed = (cds for _, cds in locus.coding if cds is not None)
        for cds in sorted(placed, key=lambda cds: (OUTPUT_ORDER.index(cds.model.source),
                                                   CODING_CLASSES.index(cds.model.chosen.class_code))):
            tid = cds.model.id
            model = CodingModel(f"{identity}-mRNA-{len(models) + 1}", cds, names.get(tid, tid))
            if model.source is ModelSource.PROTEIN and model.reference in used:
                continue
            used.add(model.reference)
            # The gene also spans models skipped below for their CDS exons, as upstream does.
            start, end = min(start, model.span.start), max(end, model.span.end)
            chain = cds.model.header.seqid, cds.model.header.strand, cds.chain
            if model.source is not ModelSource.ASSEMBLED and chain in chains:
                continue
            chains.add(chain)
            models.append(model)
        if models:
            key = output_key(first, start)
            if key not in genes or identity.startswith("XLOC"):
                genes[key] = CodingGene(identity, first, Interval(start, end), tuple(models))
    return genes, used


def drop_consumed_protein_models(genes: dict[tuple, CodingGene], consumed: dict[str, frozenset[str]],
                                 ) -> tuple[dict[tuple, CodingGene], set[str]]:
    """With external CDSs, drop protein-only models whose protein a written transcript consumed.

    ``consumed`` maps a StringTie transcript (original name) that carries an external CDS to the proteins it used
    up (see ``candidates.consumed_proteins``). Only written transcripts count. When anything is dropped, every gene
    span shrinks to the models that remain; genes keep their place in the output. Returns the genes and the
    consumed proteins.
    """
    models = [model for gene in genes.values() for model in gene.models]
    proteins = set().union(*(consumed.get(model.transcript_name, ()) for model in models
                             if model.evidence == "complete"))
    dropped = {model.id for model in models if model.source is ModelSource.PROTEIN
               and (model.transcript_name in proteins or model.reference in proteins)}
    print(f"Suppressed {len(dropped)} protein-only models supported by an emitted external-CDS transcript", flush=True)
    if not dropped:
        return genes, proteins
    remaining = {}
    for key, gene in genes.items():
        kept = tuple(model for model in gene.models if model.id not in dropped)
        if kept:
            span = Interval(min(model.span.start for model in kept), max(model.span.end for model in kept))
            remaining[key] = replace(gene, span=span, models=kept)
    return remaining, proteins
