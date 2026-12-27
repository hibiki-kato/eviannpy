from dataclasses import replace
from pathlib import Path

from ..heuristics import MIN_ALIGNMENT_FRACTION
from ..io.annotation import write_lines
from ..io.reads import fasta_sequences
from ..model import Interval, ModelSource, Origin
from ..tools import Tools
from .annotations import Alignment, Model, aligned_cds_offsets, alignments, annotated_models
from .coding import CodonPositions, STARTS, outside_transcript, stops_for, subsequence


def _transcripts(models: list[Model]):
    for model in models:
        identity = model.transcript.id
        header = replace(model.header, start=model.exons[0].start, end=model.exons[-1].end)
        yield header.with_gff_attributes(ID=identity)
        for exon in model.exons:
            yield exon.with_gff_attributes(Parent=identity)


def _repaired_span(model: Model, alignment: Alignment, sequence: bytes, mito: bool) -> Interval | None:
    start, end = aligned_cds_offsets(model, alignment)
    length = end - start
    codons = CodonPositions(sequence, mito)
    premature = codons.first_stop(start, end - 3)
    limited = end if premature is None else premature + 3
    invalid_start, invalid_end = outside_transcript(start, limited, len(sequence))
    if (invalid_start and invalid_end) or length % 3:
        return None
    fixed_start, fixed_end = codons.fix(sequence, start, limited, mito, extend_start=False)
    if (fixed_end < start or fixed_start > end or fixed_end - fixed_start < length * MIN_ALIGNMENT_FRACTION
        or subsequence(sequence, fixed_start).upper() not in STARTS
        or subsequence(sequence, fixed_end - 3).upper() not in stops_for(mito)):
        return None
    return model.coordinates.genomic(fixed_start, fixed_end, alignment.span)


def partition(tools: Tools, evidence: Path, annotation: Path, genome: Path, mito_contigs: Path,
              good: Path, broken: Path, broken_ref: Path) -> None:
    references = alignments(evidence)
    models = [
        model for model in annotated_models(annotation, references, names={}, checking=True)
        if model.chosen is not None and model.source is not ModelSource.EXTERNAL
        and not (model.source is ModelSource.PROTEIN and model.chosen.origin is Origin.EXTERNAL)
    ]
    transcript_gff = write_lines(Path("repair-transcripts.gff"), _transcripts(models))
    transcript_fasta = Path("repair-transcripts.fa")
    tools.run("gffread", "-w", transcript_fasta, "-g", genome, transcript_gff)
    sequences = fasta_sequences(transcript_fasta)
    mito = set(mito_contigs.read_text().splitlines())
    with good.open("wb") as valid, broken.open("wb") as invalid, broken_ref.open("w") as ids:
        for model in models:
            identity = model.transcript.id
            reference = model.chosen.reference_id
            sequence = sequences[identity]
            span = _repaired_span(model, references[reference], sequence, model.header.seqid in mito)
            if span is None:
                invalid.write(f">{identity}\n".encode() + sequence + b"\n")
                print(reference.partition(":")[0], file=ids)
            else:
                valid.write(f">{identity} {span.start} {span.end}\n".encode() + sequence + b"\n")
