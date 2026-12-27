"""Final combine: place a CDS on each transcript and write the loci (flowchart F0-F13).

``combine`` runs the boxes in order; each has its own module:

1. ``placement.resolve_cds`` (F2-F8) places the chosen CDS on each transcript or rejects it.
2. ``selection`` (F1, F9, F10) decides which coding models are written.
3. ``_noncoding_records`` (F12-F13) selects the lncRNA loci.
4. ``records`` turns the genes into GFF lines, and ``_unused_alignments`` writes the proteins no model used.

The numbers each box uses are in ``eviannpy.heuristics``.
"""

from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass, field, replace
from itertools import chain
from pathlib import Path
from typing import Iterator

import numpy as np

from ..heuristics import LNC_JUNCTION_DIVERSITY_MAX, LNC_MIN_SAMPLES
from ..io.annotation import Feature, write_lines
from ..io.reads import fasta_sequences
from ..model import Interval, ModelSource, Transcript, is_assembled
from .annotations import Alignment, alignments, annotated_models
from .placement import resolve_cds
from .records import children, gene_record, gene_records
from .selection import (CodingGene, Locus, drop_consumed_protein_models, may_be_written, output_key,
                        select_coding_genes)


_PROTEIN_PUNCTUATION = str.maketrans(";=%&", "____")


@dataclass(frozen=True)
class CombineInputs:
    """What one combine pass reads. The first two passes set only the alignments, the annotation and, in the
    second, the splice model. ``proteins`` marks the final pass."""

    alignments: Path  # every CDS a transcript may carry
    annotation: Path  # transcripts with their gffcompare match
    genome: Path
    mito: Path
    coding_model: Path | None = None
    repaired_cds: Path | None = None
    names: dict[str, str] = field(default_factory=dict)  # gffcompare ID to original transcript name
    proteins: Path | None = None
    partial: bool = False
    min_tpm: float = 0.0
    pools: dict[str, Transcript] = field(default_factory=dict)
    consumed: dict[str, frozenset[str]] = field(default_factory=dict)


@dataclass(frozen=True)
class Annotation:
    """The three files one combine pass writes."""

    coding: Path
    noncoding: Path
    unused_proteins: Path


def _reference_names(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    result = {}
    with path.open() as fasta:
        for line in fasta:
            if line.startswith(">"):
                identity, *description = line[1:].split()
                if description:
                    result[identity] = "_".join(description).translate(_PROTEIN_PUNCTUATION)
    return result


def _splice_weights(path: Path | None) -> tuple[np.ndarray | None, np.ndarray | None]:
    matrices = {}
    if path is None or not path.stat().st_size:
        return None, None
    with path.open() as stream:
        for line in stream:
            if line.rstrip() in {"Donor 0HMM", "Acceptor 0HMM"}:
                rows = []
                for values in stream:
                    if values.startswith("NN TRM"):
                        break
                    rows.append([*map(float, values.split()), 0.0])
                matrices[line.split()[0]] = np.array(rows)
    return matrices.get("Donor"), matrices.get("Acceptor")


def _repaired_frames(path: Path | None) -> dict[str, tuple[int, int]]:
    if path is None:
        return {}
    repairs = {}
    with path.open() as stream:
        for line in stream:
            identity, start, end = line.split()
            repairs[identity] = (int(start), int(end))
    return repairs


def _locus_index(genes: dict[tuple, CodingGene]) -> dict[str, tuple[list[int], list[int]]]:
    index: dict[str, tuple[list[int], list[int]]] = defaultdict(lambda: ([], []))
    for key in sorted(genes):
        gene = genes[key]
        starts, ends = index[gene.first.seqid]
        starts.append(gene.span.start)
        ends.append(max(ends[-1], gene.span.end) if ends else gene.span.end)
    return index


def _endpoint_overlap(index: dict, seqid: str, start: int, end: int) -> bool:
    starts, ends = index.get(seqid, ((), ()))
    for point in (start, end):
        position = bisect_right(starts, point)
        if position and ends[position - 1] >= point:
            return True
    return False


def _noncoding_records(loci: dict[str, Locus], coding: dict[tuple, CodingGene], names: dict[str, str],
                       final: bool, min_tpm: float) -> Iterator[Feature]:
    """F12-F13: a non-coding locus becomes lncRNA when no coding gene overlaps it, its junctions agree and, in the
    final pass, each StringTie transcript has enough TPM and samples."""
    index = _locus_index(coding)
    records = {}
    for locus in loci.values():
        if not locus.noncoding:
            continue
        first = locus.noncoding[0].header
        members = [model for model in locus.noncoding if model.exons]
        start, end = first.start, first.end
        if len(locus.noncoding) > 1:
            overlaps = False
            for model in members:
                start = min(start, model.header.start)
                end = max(end, model.header.end)
                if _endpoint_overlap(index, model.header.seqid, start, end):
                    overlaps = True
                    break
            if overlaps:
                continue
            junctions = [(left.end, right.start) for model in members for left, right in zip(model.exons, model.exons[1:])]
            if len(set(junctions)) / (len(junctions) + 1) > LNC_JUNCTION_DIVERSITY_MAX:
                continue
        identity = f"{locus.id}U_lncRNA"
        output = []
        count = 0
        for model in members:
            if model.contained_in is not None:
                continue
            name = names.get(model.transcript.id, model.transcript.id)
            if final and is_assembled(name):
                library_count = name.partition(":")[2].partition(":")[0]
                if (model.transcript.tpm or 0) < min_tpm or int(library_count or 0) < LNC_MIN_SAMPLES:
                    continue
            count += 1
            txid = f"{identity}-mRNA-{count}"
            output.append(replace(model.header, kind="lnc_RNA" if final else "mRNA", source="EviAnn")
                          .with_gff_attributes(ID=txid, Parent=identity, evidence_transcript_id=name, geneID=identity))
            output.extend(children(model.exons, txid, "exon"))
        if output:
            gene = gene_record(first, identity, Interval(start, end), "lncRNA")
            records[output_key(first, start)] = [gene, *output]
    for key in sorted(records):
        yield from records[key]


def _unused_alignments(references: dict[str, Alignment], used: set[str]):
    for identity, alignment in references.items():
        if identity not in used:
            yield replace(alignment.header, source=ModelSource.PROTEIN)
            for row in alignment.cds:
                yield replace(row, kind="exon", source=ModelSource.PROTEIN)
                yield replace(row, kind="CDS", source=ModelSource.PROTEIN)


def combine(inputs: CombineInputs, output: Annotation) -> Annotation:
    names = inputs.names
    references = alignments(inputs.alignments)
    genome = fasta_sequences(inputs.genome)
    mito = set(inputs.mito.read_text().splitlines())
    donor, acceptor = _splice_weights(inputs.coding_model)
    repairs = _repaired_frames(inputs.repaired_cds)
    # F0-F8: group the models by locus and resolve each coding model's CDS.
    loci: dict[str, Locus] = {}
    for model in annotated_models(inputs.annotation, references, names=names, pools=inputs.pools):
        locus = loci.setdefault(model.locus, Locus(model.locus))
        if model.chosen is None:
            locus.noncoding.append(model)
            continue
        cds = None
        if may_be_written(model):
            seqid = model.header.seqid
            cds = resolve_cds(model, references[model.chosen.reference_id], genome[seqid], seqid in mito,
                              repairs.get(model.transcript.id), donor, acceptor, inputs.partial)
        locus.coding.append((model, cds))
    genes, used = select_coding_genes(loci, names)
    # lncRNAs are checked against the genes before F10 drops any, as upstream does.
    noncoding = list(_noncoding_records(loci, genes, names, inputs.proteins is not None, inputs.min_tpm))
    if inputs.consumed:
        genes, proteins = drop_consumed_protein_models(genes, inputs.consumed)
        used |= proteins
    descriptions = _reference_names(inputs.proteins)
    coding = (record for key in sorted(genes) for record in gene_records(genes[key], descriptions))
    write_lines(output.coding, chain(("##gff-version 3", "# EviAnn automated annotation"), coding))
    write_lines(output.noncoding, noncoding)
    write_lines(output.unused_proteins, _unused_alignments(references, used))
    return output
