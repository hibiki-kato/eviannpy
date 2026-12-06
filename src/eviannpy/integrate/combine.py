from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Iterator

import numpy as np

from ..io.annotation import Feature, write_lines
from ..io.reads import fasta_sequences
from ..model import Interval, Transcript
from .annotations import CODING_CLASSES, SOURCES, Alignment, Model, aligned_cds_offsets, alignments, annotated_models
from .coding import CodonPositions, MIN_ALIGNMENT_FRACTION, STARTS, extend_cds, outside_transcript, stops_for, subsequence


_TERMINAL_FLANK = 48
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


def _adjusted_exons(model: Model, before: bytes, after: bytes) -> Model:
    adjusted = model.coordinates.with_flanks(len(before), len(after))
    exons = tuple(replace(row, start=new.start, end=new.end) for row, new in zip(model.exons, adjusted.exons))
    return replace(model, exons=exons)


def resolve_cds(model: Model, reference: Alignment, genome: bytes, mitochondrial: bool,
                repair: tuple[int, int] | None, donor: np.ndarray | None,
                acceptor: np.ndarray | None, partial: bool, external_only: bool) -> ResolvedCds | None:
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

    codons = CodonPositions(sequence, mitochondrial)
    stop = codons.first_stop(start, end - 3)
    if stop is not None and stop > 0:
        end = stop + 3
    fixed_start, fixed_end = codons.fix(sequence, start, end, mitochondrial, extend_start=True)
    before, after = coordinates.flanks(genome, _TERMINAL_FLANK)
    if len(before) == len(after) == _TERMINAL_FLANK and (
        fixed_end - fixed_start < original_length * MIN_ALIGNMENT_FRACTION
        or subsequence(sequence, fixed_start).upper() not in STARTS
        or subsequence(sequence, fixed_end - 3).upper() not in stop_codons
    ):
        fixed_start, fixed_end, before, after = extend_cds(sequence, before, after, start, end, mitochondrial,
                                                           donor, acceptor)
        if before or after:
            model = _adjusted_exons(model, before, after)
            sequence = before + sequence + after
    length = fixed_end - fixed_start
    if length < original_length * MIN_ALIGNMENT_FRACTION:
        return None
    region = model.coordinates.genomic(fixed_start, fixed_end, reference.span)
    if model.original_span.start > region.end or model.original_span.end < region.start:
        return None
    first = subsequence(sequence, fixed_start)
    last = subsequence(sequence, fixed_end - 3)
    valid_ends = int(first.upper() in STARTS) + int(last.upper() in stop_codons)
    if valid_ends < (1 if partial else 2):
        return None
    if model.chosen.class_code not in {"=", "k", "j"} and modified and length < MIN_ALIGNMENT_FRACTION * len(sequence):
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


def _splice_weights(path: Path) -> tuple[np.ndarray | None, np.ndarray | None]:
    matrices = {}
    if not path.stat().st_size:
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
    evidence = "protein_only" if model.header.source == "EviAnnP" else "complete"
    if model.chosen.reference_id.startswith("XLOC_"):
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
    records = {}
    references = {}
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
            output.extend(_transcript_records(item, parts, transcript_id, identity, original, descriptions))
        if output:
            gene = _gene(first, identity, Interval(start, end), "protein_coding")
            key = _gene_key(gene)
            if key not in records or identity.startswith("XLOC"):
                records[key] = [gene, *output]
    return records, used, references


def _suppress_supported_proteins(records: dict, references: dict[str, str],
                                 supporting: dict[str, frozenset[str]]) -> tuple[set[str], int]:
    transcripts = [row.attrs for group in records.values() for row in group if row.kind == "mRNA"]
    used = set().union(*(supporting.get(a["evidence_transcript_id"], ()) for a in transcripts
                         if a["evidence"] == "complete"))
    removed = {a["ID"] for a in transcripts if a["evidence"] == "protein_only"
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
            if len(set(junctions)) / (len(junctions) + 1) > 0.66:
                continue
        identity = f"{locus.id}U_lncRNA"
        output = []
        count = 0
        for model in members:
            if model.contained:
                continue
            name = names.get(model.transcript.id, model.transcript.id)
            if final and name.startswith(("MSTRG", "STRG")):
                library_count = name.partition(":")[2].partition(":")[0]
                if (model.transcript.tpm or 0) < min_tpm or int(library_count or 0) < 2:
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


def combine(alignments_path: Path, annotation: Path, genome_path: Path, mito_path: Path,
            pwm: Path, repaired: Path, coding_output: Path, noncoding_output: Path,
            unused_output: Path, *, names: dict[str, str], proteins: Path | None,
            partial: bool, min_tpm: float, pools: dict[str, Transcript] | None = None,
            supporting: dict[str, frozenset[str]] | None = None) -> None:
    references = alignments(alignments_path)
    genome = fasta_sequences(genome_path)
    mito = set(mito_path.read_text().splitlines())
    donor, acceptor = _splice_weights(pwm)
    repairs = {}
    with repaired.open() as stream:
        for line in stream:
            identity, start, end = line.split()
            repairs[identity] = (int(start), int(end))
    loci: dict[str, Locus] = {}
    for model in annotated_models(annotation, references, names=names, pools=pools):
        locus = loci.setdefault(model.locus, Locus(model.locus))
        if model.chosen is None:
            locus.noncoding.append(model)
            continue
        result = None
        if not model.contained and model.chosen.class_code in _CLASSES and model.header.source in _SOURCES:
            identity = model.transcript.id
            external = identity.endswith("_EXTERNAL") or names.get(identity, "").endswith("_EXTERNAL")
            seqid = model.header.seqid
            result = resolve_cds(model, references[model.chosen.reference_id], genome[seqid], seqid in mito,
                                 repairs.get(identity), donor, acceptor, partial, external)
        locus.coding.append((model, result))
    coding, used, emitted_references = _coding_records(loci, names, _reference_names(proteins))
    noncoding = list(_noncoding_records(loci, coding, names, proteins is not None, min_tpm))
    if supporting:
        supporting_ids, count = _suppress_supported_proteins(coding, emitted_references, supporting)
        used.update(supporting_ids)
        print(f"Suppressed {count} protein-only models supported by an emitted external-CDS transcript", flush=True)
    with coding_output.open("w") as output:
        print("##gff-version 3", "# EviAnn automated annotation", sep="\n", file=output)
        for key in sorted(coding):
            for row in coding[key]:
                print(row, file=output)
    write_lines(noncoding_output, noncoding)
    write_lines(unused_output, _unused_alignments(references, used))
