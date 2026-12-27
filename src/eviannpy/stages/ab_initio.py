from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
import re

from ..driver import nonempty
from ..io.annotation import features, read_features, write_lines
from ..tools import Tools
from .splice_models import masked_fasta
from .common import EvidenceMode, Inputs, compare, final_combine, gffread, ids, write_bytes, write_ids


_TRAINING_MODEL = re.compile(
    r"^ID=\S+-mRNA-1;Parent=(\S+);evidence_protein_id=\S+;"
    r"evidence_transcript_id=\S+;start_codon=\S{3};stop_codon=\S{3};class=[=k];"
)


def run(config: Inputs, tools: Tools) -> None:
    f = config.file
    directory = Path("ab_initio")
    directory.mkdir()
    training_fasta = directory / f("training.fa")
    with config.genome.open() as genome:
        write_lines(training_fasta, (line.split()[0] if line.split() else "" for line in genome))
    training_gff = write_lines(directory / "snap-training.gff", _training_rows(f("k.gff")))
    training_zff = directory / f("k.zff")
    tools.run("gff3_to_zff.pl", training_fasta, training_gff, stdout=training_zff)
    coding_ids = write_ids(Path("snap-known-cds.txt"), ids(f("k.gff"), "evidence_transcript_id"))
    nomatch = write_bytes(f("spliceFiltered.nomatch.gtf"),
                          gffread(tools, "--nids", coding_ids, f("spliceFiltered.gtf")))

    tools.run("fathom", "-categorize", 400, training_zff.name, training_fasta.name, cwd=directory)
    tools.run("fathom", "-export", 400, "-plus", "uni.ann", "uni.dna", cwd=directory)
    tools.run("forge", "export.ann", "export.dna", cwd=directory)
    tools.run("hmm-assembler.pl", "-A", "2:30", "-D", "2:15", "-M", "2:15", "-S", "0:9",
              "-C", 4, "-I", 4, "-N", 4, "Org", ".", cwd=directory, stdout=directory / "Org.hmm")
    mask = write_bytes(directory / "mask.gff", gffread(tools, "-M", nomatch))
    masked = masked_fasta(training_fasta, mask)
    batches = _fasta_batches(directory, masked)
    snap_input = _predict_strands(config, tools, directory, batches)
    merged = gffread(tools, "-i", config.max_intron, "-T", *snap_input)

    def indexed_transcripts():
        index = 0
        for row in features(merged.decode().splitlines()):
            index += row.kind == "transcript"
            if tid := row.attrs.get("transcript_id"):
                yield replace(row, annotation=f'transcript_id "{tid}.{index}"')

    combined_snap = write_lines(f("snap.combined.gtf"), indexed_transcripts())
    supported = tools.run("trmap", "-c", "=", f("palign.fixed.gff"), combined_snap)
    supported += tools.run("trmap", "-c", "k=", f("spliceFiltered.gtf"), combined_snap)
    keep = {line[1:].split()[0] for line in supported.decode().splitlines() if line.startswith(">")}
    prediction = write_lines(f("snap.filtered.gff"), _cds_rows(combined_snap, keep))
    if not nonempty(prediction):
        return

    snap_hits = compare(tools, prediction, nomatch, f("snapref"))
    selected = ids(snap_hits, "transcript_id", "=", "k")
    selection_file = write_ids(Path("snap-matches.txt"), selected)
    native = gffread(tools, "-F", "--nids", selection_file, f("protref.all.annotated.class.gff"))
    modeled = _snap_matches(tools, snap_hits)
    annotated = write_bytes(Path("all-with-snap.gff"), native + modeled.read_bytes())
    alignments = write_bytes(Path("palign-with-snap.gff"), f("palign.all.gff").read_bytes() + prediction.read_bytes())
    snap_proteins = gffread(tools, "-y", "/dev/stdout", "-g", config.genome, prediction)
    supplied_proteins = config.cds_proteins if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY else config.proteins
    proteins = write_bytes(Path("proteins-with-snap.faa"), supplied_proteins.read_bytes() + snap_proteins)
    final_combine(config, tools, transcripts=f("all.combined.gtf"), alignments=alignments, annotation=annotated,
                  proteins=proteins, coding_model=f("coding.pwm"), repaired_cds=f("fixed_cds.txt"))


def _training_rows(coding: Path):
    active = False
    for row in read_features(coding):
        if row.kind == "mRNA":
            match = _TRAINING_MODEL.match(row.annotation)
            active = bool(match)
            if match:
                gene = replace(row, kind="gene")
                yield gene.with_gff_attributes(ID=match[1], geneID=match[1])
                yield gene
        elif active and row.kind != "gene":
            yield row


def _fasta_batches(directory: Path, fasta: bytes) -> list[Path]:
    size = 0
    batches = []
    lines = []
    for line in fasta.splitlines(keepends=True):
        if line.startswith(b">"):
            if size >= 100_000_000:
                batches.append(write_bytes(directory / f"batch_{len(batches) + 1}.fasta", b"".join(lines)))
                size = 0
                lines.clear()
        else:
            size += len(line.rstrip())
        lines.append(line)
    if lines:
        batches.append(write_bytes(directory / f"batch_{len(batches) + 1}.fasta", b"".join(lines)))
    return sorted(batches)


def _predict_strands(config: Inputs, tools: Tools, directory: Path, batches: list[Path]) -> list[Path]:
    def predict(job: tuple[str, Path]) -> Path:
        strand, batch = job
        output = batch.with_name(f"{batch.name}.{strand}.gff")
        tools.run("snap", "-lcmask", "-min-score", 0, f"-{strand}", "-gff", "-quiet",
                  "Org.hmm", batch.name, cwd=directory, stdout=output)
        return output

    strands = (("plus", "f"), ("minus", "r"))
    jobs = [(strand, batch) for strand, _ in strands for batch in batches]
    with ThreadPoolExecutor(max_workers=2 * (config.threads // 4 + 1)) as executor:
        predictions = list(executor.map(predict, jobs))
    outputs = []
    for index, (strand, suffix) in enumerate(strands):
        files = predictions[index * len(batches):(index + 1) * len(batches)]
        rows = (
            replace(row, seqid=row.seqid.split()[0], kind="exon",
                    annotation=f'transcript_id "{row.annotation}{suffix}"')
            for path in files for row in read_features(path)
        )
        outputs.append(write_lines(directory / f"snap-{strand}.gtf", rows))
    return outputs


def _cds_rows(path: Path, keep: set[str]):
    for row in read_features(path):
        tid = row.attrs.get("transcript_id")
        if tid not in keep:
            continue
        if row.kind == "transcript":
            yield replace(row, kind="gene").with_gff_attributes(ID=tid)
        else:
            yield row.with_gff_attributes(Parent=tid)
            yield replace(row, kind="CDS").with_gff_attributes(Parent=tid)


def _snap_matches(tools: Tools, snap_hits: Path) -> Path:
    def retained():
        active = False
        for row in features(gffread(tools, "-F", snap_hits).decode().splitlines()):
            if row.kind == "transcript":
                active = row.attrs.get("class_code") in {"=", "k"}
            if active:
                annotation = row.annotation.replace("geneID=XLOC_", "geneID=AXLOC_").replace("xloc=XLOC_", "xloc=AXLOC_")
                yield replace(row, annotation=annotation)
    return write_lines(Path("snap-matches.gff"), retained())
