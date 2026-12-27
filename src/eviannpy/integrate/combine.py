"""Final combine: place a CDS on each transcript and write the loci (flowchart F1-F13).

``combine`` runs the boxes in order:

1. ``resolve_cds`` (F2-F8) places the chosen CDS on each transcript or rejects it.
2. ``_coding_records`` (F9-F10) emits coding models per locus and marks their proteins used.
3. ``_retire_consumed_protein_only_models`` (F10) removes protein-only models whose protein was consumed by an
   emitted transcript with an external CDS (see ``candidates.consumed_proteins``).
4. ``_noncoding_records`` (F12-F13) emits lncRNA loci.
5. ``_unused_alignments`` writes the proteins no model used.

The numbers each box uses are in ``eviannpy.heuristics``.
"""

from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Iterator

import numpy as np

from ..heuristics import (CODING_CLASSES, LNC_JUNCTION_DIVERSITY_MAX, LNC_MIN_SAMPLES, MIN_ALIGNMENT_FRACTION,
                          STRONG_MATCH_CLASSES, TERMINAL_FLANK)
from ..io.annotation import Feature, write_lines
from ..io.reads import fasta_sequences
from ..model import Interval, Transcript, is_assembled, is_external, is_transcript_cds
from .annotations import SOURCES, Alignment, Model, aligned_cds_offsets, alignments, annotated_models
from .coding import CodonPositions, STARTS, extend_cds, outside_transcript, stops_for, subsequence


_SOURCES = {source: i for i, source in enumerate(SOURCES)}
_CLASSES = {code: i for i, code in enumerate(CODING_CLASSES)}
_PROTEIN_PUNCTUATION = str.maketrans(";=%&", "____")


@dataclass(frozen=True)
class ResolvedCds:
    model: Model
    region: Interval
    start_codon: str
    stop_codon: str


@dataclass
class Locus:
    id: str
    coding: list[tuple[Model, ResolvedCds | None]] = field(default_factory=list)
    noncoding: list[Model] = field(default_factory=list)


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


def _adjusted_exons(model: Model, before: bytes, after: bytes) -> Model:
    adjusted = model.coordinates.with_flanks(len(before), len(after))
    exons = tuple(replace(row, start=new.start, end=new.end) for row, new in zip(model.exons, adjusted.exons))
    return replace(model, exons=exons)


def resolve_cds(model: Model, reference: Alignment, genome: bytes, mitochondrial: bool,
                repair: tuple[int, int] | None, donor: np.ndarray | None,
                acceptor: np.ndarray | None, partial: bool, external_only: bool) -> ResolvedCds | None:
    """F2-F8: put the chosen CDS on the transcript, or return None to drop it. External CDSs are taken as given."""
    # F2: place the CDS (or its repaired frame) on the transcript.
    coordinates = model.coordinates
    sequence = coordinates.sequence(genome)
    start, end = repair if repair is not None else aligned_cds_offsets(model, reference)
    original_length = end - start
    invalid_start, invalid_end = outside_transcript(start, end, len(sequence))
    if invalid_start and invalid_end:
        return None
    if invalid_start:
        start = end % 3
    if invalid_end:
        end = len(sequence) - (len(sequence) - start) % 3
    if external_only:
        return ResolvedCds(model, reference.span, subsequence(sequence, start).decode(),
                           subsequence(sequence, end - 3).decode())

    # F3: CDS length must be a multiple of 3; trim at the end with a valid start, else at the start with a stop.
    modified = repair is not None or invalid_start or invalid_end
    stop_codons = stops_for(mitochondrial)
    remainder = (end - start) % 3
    if remainder:
        modified = True
        if subsequence(sequence, start).upper() in STARTS:
            end -= remainder
        elif end < len(sequence) and subsequence(sequence, end - 3).upper() in stop_codons:
            start += remainder
        else:
            return None

    # F4: cut at in-frame stops. F5: find start and stop, extending into the genome when the CDS reaches an end.
    codons = CodonPositions(sequence, mitochondrial)
    stop = codons.first_stop(start, end - 3)
    if stop is not None and stop > 0:
        end = stop + 3
    fixed_start, fixed_end = codons.fix(sequence, start, end, mitochondrial, extend_start=True)
    before, after = coordinates.flanks(genome, TERMINAL_FLANK)
    if len(before) == len(after) == TERMINAL_FLANK and (
        fixed_end - fixed_start < original_length * MIN_ALIGNMENT_FRACTION
        or subsequence(sequence, fixed_start).upper() not in STARTS
        or subsequence(sequence, fixed_end - 3).upper() not in stop_codons
    ):
        fixed_start, fixed_end, before, after = extend_cds(sequence, before, after, start, end, mitochondrial,
                                                           donor, acceptor)
        if before or after:
            model = _adjusted_exons(model, before, after)
            sequence = before + sequence + after
    # F6: the CDS must keep most of the aligned protein length.
    length = fixed_end - fixed_start
    if length < original_length * MIN_ALIGNMENT_FRACTION:
        return None
    region = model.coordinates.genomic(fixed_start, fixed_end, reference.span)
    if model.original_span.start > region.end or model.original_span.end < region.start:
        return None
    # F7: start and stop both present (--partial: at least one).
    first = subsequence(sequence, fixed_start)
    last = subsequence(sequence, fixed_end - 3)
    valid_ends = int(first.upper() in STARTS) + int(last.upper() in stop_codons)
    if valid_ends < (1 if partial else 2):
        return None
    # F8: a weak match whose CDS changed must still cover most of the transcript.
    if (model.chosen.class_code not in STRONG_MATCH_CLASSES and modified
            and length < MIN_ALIGNMENT_FRACTION * len(sequence)):
        return None
    return ResolvedCds(model, region, first.decode() if first.upper() in STARTS else "MISSING",
                       last.decode() if last.upper() in stop_codons else "MISSING")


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


def _segments(coding: ResolvedCds) -> tuple[int, int, tuple[Feature, ...]]:
    exons = coding.model.exons
    start, end = coding.region.start, coding.region.end
    low = next((i for i, exon in enumerate(exons) if exon.start <= start <= exon.end), 0)
    high = next((i for i in range(len(exons) - 1, -1, -1) if exons[i].start <= end <= exons[i].end), len(exons) - 1)
    if low >= high:
        return low, high, (replace(exons[low], kind="CDS", start=start, end=end),)
    return low, high, (replace(exons[low], kind="CDS", start=start),
                       *(replace(exon, kind="CDS") for exon in exons[low + 1:high]),
                       replace(exons[high], kind="CDS", end=end))


def _gene(row: Feature, locus: str, span: Interval, biotype: str) -> Feature:
    return replace(row, kind="gene", source="EviAnn", start=span.start, end=span.end).with_gff_attributes(
        ID=locus, geneID=locus, gene_biotype=biotype,
    )


def _children(rows, identity: str, suffix: str):
    for index, row in enumerate(rows, 1):
        yield replace(row, source="EviAnn").with_gff_attributes(ID=f"{identity}:{suffix}:{index}", Parent=identity)


def _transcript_records(cds: ResolvedCds, parts: tuple, transcript: str, gene: str,
                        evidence_transcript: str, descriptions: dict[str, str]) -> list[Feature]:
    model = cds.model
    low, high, segments = parts
    evidence_protein = model.chosen.reference_id.partition(":")[0]
    if evidence_protein in descriptions:
        evidence_protein += ":" + descriptions[evidence_protein]
    # A protein alignment used as a transcript is protein-only evidence only while it carries its own CDS.
    own_cds = model.header.source == "EviAnnP" and evidence_transcript == model.chosen.reference_id
    evidence = "protein_only" if own_cds else "complete"
    if is_transcript_cds(model.chosen.reference_id):
        evidence = "transcript_only"
    header = replace(model.header, kind="mRNA", source="EviAnn", start=min(model.header.start, cds.region.start),
                     end=max(model.header.end, cds.region.end)).with_gff_attributes(**{
        "ID": transcript, "Parent": gene, "evidence_protein_id": evidence_protein,
        "evidence_transcript_id": evidence_transcript, "start_codon": cds.start_codon,
        "stop_codon": cds.stop_codon, "class": model.chosen.class_code, "evidence": evidence,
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
    output = [header, *_children(exons, transcript, "exon"), *_children(before, transcript, first_label),
              *_children(segments, transcript, "cds")]
    output.extend(replace(row, source="EviAnn").with_gff_attributes(
        ID=f"{transcript}:{last_label}:{index}", Parent=transcript,
    ) for index, row in enumerate(after, after_index))
    return output


def _gene_key(row: Feature) -> tuple:
    return row.seqid, row.start, row.strand == "-"


def _coding_records(loci: dict[str, Locus], names: dict[str, str], descriptions: dict[str, str]):
    """F9-F10: per locus, StringTie models first, then protein-only, then external-only; within each = k j m n.

    A protein-only model is skipped when its protein is already used, and a protein-only or external model when
    its CDS chain is already output. Every emitted model marks its protein used. ``from_proteins`` holds the IDs of
    the emitted protein-only models, whatever their evidence label.
    """
    records = {}
    references = {}
    from_proteins = set()
    used, chains = set(), set()
    for identity, locus in loci.items():
        if not locus.coding:
            continue
        first = locus.coding[0][0].header
        start, end = first.start, first.end
        output = []
        members = (item for _, item in locus.coding if item is not None and
                   item.model.header.source in _SOURCES and item.model.chosen.class_code in _CLASSES)
        ordered = sorted(members, key=lambda item: (
            _SOURCES[item.model.header.source], _CLASSES[item.model.chosen.class_code],
        ))
        index = 0
        for item in ordered:
            model = item.model
            reference = model.chosen.reference_id
            origin = model.header.source
            if origin == "EviAnnP" and reference in used:
                continue
            used.add(reference)
            start = min(start, model.header.start, item.region.start)
            end = max(end, model.header.end, item.region.end)
            parts = _segments(item)
            chain = model.header.seqid, model.header.strand, tuple((part.start, part.end) for part in parts[2])
            if origin in {"EviAnnP", "EviAnnE"} and chain in chains:
                continue
            chains.add(chain)
            index += 1
            transcript_id = f"{identity}-mRNA-{index}"
            original = names.get(model.transcript.id, model.transcript.id)
            references[transcript_id] = reference
            if origin == "EviAnnP":
                from_proteins.add(transcript_id)
            output.extend(_transcript_records(item, parts, transcript_id, identity, original, descriptions))
        if output:
            gene = _gene(first, identity, Interval(start, end), "protein_coding")
            key = _gene_key(gene)
            if key not in records or identity.startswith("XLOC"):
                records[key] = [gene, *output]
    return records, used, references, from_proteins


def _retire_consumed_protein_only_models(records: dict, references: dict[str, str], from_proteins: set[str],
                                         consumed: dict[str, frozenset[str]]) -> tuple[set[str], int]:
    """F10 for external CDSs: drop protein-only models whose protein an emitted transcript consumed.

    ``consumed`` maps a StringTie transcript (original name) that carries an external CDS to the proteins it used
    up. Only emitted transcripts count. Gene spans shrink to the models that remain.
    """
    transcripts = [row.attrs for group in records.values() for row in group if row.kind == "mRNA"]
    used = set().union(*(consumed.get(a["evidence_transcript_id"], ()) for a in transcripts
                         if a["evidence"] == "complete"))
    removed = {a["ID"] for a in transcripts if a["ID"] in from_proteins
               and (a["evidence_transcript_id"] in used or references[a["ID"]] in used)}
    if not removed:
        return used, 0
    for key, (gene, *members) in list(records.items()):
        retained = []
        for row in members:
            a = row.attrs
            if a.get("ID") not in removed and a.get("Parent") not in removed:
                retained.append(row)
        mRNAs = [row for row in retained if row.kind == "mRNA"]
        if not mRNAs:
            del records[key]
            continue
        gene = replace(gene, start=min(row.start for row in mRNAs), end=max(row.end for row in mRNAs))
        records[key] = [gene, *retained]
    return used, len(removed)


def _locus_index(groups: dict[tuple, list[Feature]]) -> dict[str, tuple[list[int], list[int]]]:
    index: dict[str, tuple[list[int], list[int]]] = defaultdict(lambda: ([], []))
    for key in sorted(groups):
        gene = groups[key][0]
        starts, ends = index[gene.seqid]
        starts.append(gene.start)
        ends.append(max(ends[-1], gene.end) if ends else gene.end)
    return index


def _endpoint_overlap(index: dict, seqid: str, start: int, end: int) -> bool:
    starts, ends = index.get(seqid, ((), ()))
    for point in (start, end):
        position = bisect_right(starts, point)
        if position and ends[position - 1] >= point:
            return True
    return False


def _noncoding_records(loci: dict[str, Locus], coding: dict, names: dict[str, str],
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
            if model.contained:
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
            output.extend(_children(model.exons, txid, "exon"))
        if output:
            gene = _gene(first, identity, Interval(start, end), "lncRNA")
            records[_gene_key(gene)] = [gene, *output]
    for key in sorted(records):
        yield from records[key]


def _unused_alignments(references: dict[str, Alignment], used: set[str]):
    for identity, alignment in references.items():
        if identity not in used:
            yield replace(alignment.header, source="EviAnnP")
            for row in alignment.cds:
                yield replace(row, kind="exon", source="EviAnnP")
                yield replace(row, kind="CDS", source="EviAnnP")


def _repaired_frames(path: Path | None) -> dict[str, tuple[int, int]]:
    if path is None:
        return {}
    repairs = {}
    with path.open() as stream:
        for line in stream:
            identity, start, end = line.split()
            repairs[identity] = (int(start), int(end))
    return repairs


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
        result = None
        if not model.contained and model.chosen.class_code in _CLASSES and model.header.source in _SOURCES:
            identity = model.transcript.id
            external = is_external(identity) or is_external(names.get(identity))
            seqid = model.header.seqid
            result = resolve_cds(model, references[model.chosen.reference_id], genome[seqid], seqid in mito,
                                 repairs.get(identity), donor, acceptor, inputs.partial, external)
        locus.coding.append((model, result))
    coding, used, emitted_references, from_proteins = _coding_records(loci, names, _reference_names(inputs.proteins))
    noncoding = list(_noncoding_records(loci, coding, names, inputs.proteins is not None, inputs.min_tpm))
    if inputs.consumed:
        consumed_ids, count = _retire_consumed_protein_only_models(coding, emitted_references, from_proteins,
                                                                   inputs.consumed)
        used.update(consumed_ids)
        print(f"Suppressed {count} protein-only models supported by an emitted external-CDS transcript", flush=True)
    with output.coding.open("w") as stream:
        print("##gff-version 3", "# EviAnn automated annotation", sep="\n", file=stream)
        for key in sorted(coding):
            for row in coding[key]:
                print(row, file=stream)
    write_lines(output.noncoding, noncoding)
    write_lines(output.unused_proteins, _unused_alignments(references, used))
    return output
