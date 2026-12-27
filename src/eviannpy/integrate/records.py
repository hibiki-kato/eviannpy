"""GFF lines of the selected genes."""

from collections.abc import Iterator
from dataclasses import replace

from ..io.annotation import Feature
from ..model import Interval
from .placement import ResolvedCds
from .selection import CodingGene, CodingModel


def cds_records(cds: ResolvedCds) -> tuple[Feature, ...]:
    exons = cds.model.exons
    return tuple(replace(exons[i], kind="CDS", start=start, end=end)
                 for i, (start, end) in enumerate(cds.chain, cds.first_exon))


def gene_record(row: Feature, locus: str, span: Interval, biotype: str) -> Feature:
    return replace(row, kind="gene", source="EviAnn", start=span.start, end=span.end).with_gff_attributes(
        ID=locus, geneID=locus, gene_biotype=biotype,
    )


def children(rows, identity: str, suffix: str):
    for index, row in enumerate(rows, 1):
        yield replace(row, source="EviAnn").with_gff_attributes(ID=f"{identity}:{suffix}:{index}", Parent=identity)


def _transcript_records(coding: CodingModel, gene: str, descriptions: dict[str, str]) -> list[Feature]:
    cds, model, transcript = coding.cds, coding.cds.model, coding.id
    low, high, segments = cds.first_exon, cds.last_exon, cds_records(cds)
    evidence_protein = coding.reference.partition(":")[0]
    if evidence_protein in descriptions:
        evidence_protein += ":" + descriptions[evidence_protein]
    header = replace(model.header, kind="mRNA", source="EviAnn", start=coding.span.start,
                     end=coding.span.end).with_gff_attributes(**{
        "ID": transcript, "Parent": gene, "evidence_protein_id": evidence_protein,
        "evidence_transcript_id": coding.transcript_name, "start_codon": cds.start_codon,
        "stop_codon": cds.stop_codon, "class": model.chosen.class_code, "evidence": coding.evidence,
        "num_exons": str(len(model.exons)),
    })

    exons = model.exons
    if len(exons) == 1:
        exon = exons[0]
        exons = (replace(exon, start=min(exon.start, cds.region.start), end=max(exon.end, cds.region.end)),)
    first, last = ("three", "five") if header.strand == "-" else ("five", "three")
    first_label, last_label = ("3UTR", "5UTR") if header.strand == "-" else ("5UTR", "3UTR")
    before = [replace(exon, kind=f"{first}_prime_UTR") for exon in exons[:low]]
    after = [replace(exon, kind=f"{last}_prime_UTR") for exon in exons[high + 1:]]
    if cds.region.start > exons[low].start:
        before.append(replace(exons[low], kind=f"{first}_prime_UTR", end=cds.region.start - 1))
    if cds.region.end < exons[high].end:
        after.insert(0, replace(exons[high], kind=f"{last}_prime_UTR", start=cds.region.end + 1))
    after_index = 1 if cds.region.end < exons[high].end else 2
    output = [header, *children(exons, transcript, "exon"), *children(before, transcript, first_label),
              *children(segments, transcript, "cds")]
    output.extend(replace(row, source="EviAnn").with_gff_attributes(
        ID=f"{transcript}:{last_label}:{index}", Parent=transcript,
    ) for index, row in enumerate(after, after_index))
    return output


def gene_records(gene: CodingGene, descriptions: dict[str, str]) -> Iterator[Feature]:
    yield gene_record(gene.first, gene.id, gene.span, "protein_coding")
    for model in gene.models:
        yield from _transcript_records(model, gene.id, descriptions)
