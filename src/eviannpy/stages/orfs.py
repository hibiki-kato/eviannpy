from dataclasses import replace
from pathlib import Path
import re

from ..driver import nonempty
from ..integrate.repair import partition
from ..io import fasta
from ..io.annotation import features, read_features, write_lines
from ..tools import Tools
from .common import Inputs, gffread, write_bytes


def _predict(
    config: Inputs, tools: Tools, transcripts: Path, proteins: Path,
    db: str, hits: Path,
) -> None:
    if not nonempty(transcripts) or not nonempty(proteins):
        hits.touch()
        return
    tools.run("TransDecoder.LongOrfs", "-m", config.min_prot, "-S", "-t", transcripts,
              stdout=Path(f"{db}.LongOrfs.out"))
    orfs = Path(f"{transcripts}.transdecoder_dir") / "longest_orfs.pep"
    if not nonempty(orfs):
        hits.touch()
        return
    tools.run("makeblastdb", "-in", proteins, "-input_type", "fasta", "-dbtype", "prot", "-out", db,
              stdout=Path(f"{db}.makeblastdb.out"))
    tools.run("blastp", "-query", orfs, "-db", db, "-max_target_seqs", 1, "-outfmt", 6,
              "-evalue", "0.000001", "-num_threads", config.threads, stdout=hits)
    tools.run("TransDecoder.Predict", "-t", transcripts, "--single_best_only", "--retain_blastp_hits", hits,
              stdout=Path(f"{db}.Predict.out"))


def transcript_only_cds(config: Inputs, tools: Tools, noncoding: Path) -> Path:
    """UT, TD: predict CDSs on the transcripts that matched no protein."""
    f = config.file
    output = Path("transcript-cds.gff")
    if not nonempty(noncoding):
        output.touch()
        return output
    transcripts = f("lncRNA.fa")
    tools.run("gffread", "-g", config.genome, "-w", transcripts, noncoding)
    _predict(config, tools, transcripts, config.unique_proteins, "proteins", f("proteins.blastp"))
    predicted = Path(f"{transcripts}.transdecoder.gff3")
    if not nonempty(predicted):
        output.touch()
        return output

    def noninternal():
        keep = False
        for row in read_features(predicted):
            if row.kind == "gene":
                keep = "ORF type:internal" not in row.annotation
            if keep:
                yield row

    source = write_lines(Path("noninternal.gff"), noninternal())
    coding = write_lines(Path("projected-cds.tlf"), project_cds(tools, source, noncoding))
    formatted = gffread(tools, "-C", stdin=coding).decode().splitlines()
    output_rows = features(formatted)
    return write_lines(output, (replace(row, kind="gene") if row.kind == "mRNA" else row for row in output_rows))


def project_cds(tools: Tools, predicted: Path, transcripts: Path):
    regions = {}
    for row in features(gffread(tools, "--tlf", predicted).decode().splitlines()):
        attrs = row.attrs
        if "CDS" in attrs and "CDSphase" in attrs:
            regions[row.seqid] = tuple(map(int, attrs["CDS"].split(":")))
    for row in features(gffread(tools, "--tlf", transcripts).decode().splitlines()):
        attr = row.attrs
        span = regions.get(attr.get("ID"))
        if span is None:
            yield str(row)
            continue
        exons = [tuple(map(int, exon.split("-"))) for exon in attr["exons"].split(",")]
        start, end = _genomic_cds(exons, row.strand, *span)
        columns = row.annotation.split(";")
        annotation = ";".join((*columns[:3], f"CDS={start}:{end}", "CDSphase=0", columns[3]))
        yield str(replace(row, kind="mRNA", annotation=annotation)).replace("_lncRNA", "")


def _genomic_cds(exons: list[tuple[int, int]], strand: str, start: int, end: int) -> tuple[int, int]:
    if strand == "-":
        length = sum(hi - lo + 1 for lo, hi in exons)
        start, end = length - end + 1, length - start + 1
    offset = 1
    mapped_start = mapped_end = 0
    for lo, hi in exons:
        stop = offset + hi - lo
        if not mapped_start and start <= stop:
            mapped_start = lo + start - offset
        if offset <= end <= stop:
            mapped_end = lo + end - offset
            break
        offset = stop + 1
    return mapped_start, mapped_end


def repair_broken_cds(
    config: Inputs, tools: Tools, alignments: Path, annotated: Path, proteins: Path,
    *, transcript_cds: Path,
) -> Path:
    """BR: write the repaired frame of each broken CDS that keeps its protein homology."""
    f = config.file
    output = f("fixed_cds.txt")
    suffixes = ("good_cds.fa", "broken_cds.fa", "broken_ref.txt")
    temporary = [f(suffix + ".tmp") for suffix in suffixes]
    partition(tools, alignments, annotated, config.genome, config.mito, *temporary)
    for path, suffix in zip(temporary, suffixes):
        path.replace(f(suffix))
    if nonempty(transcript_cds):
        transdecoder_proteins = gffread(tools, "-y", "/dev/stdout", "-g", config.genome, transcript_cds)
        proteins = write_bytes(Path("repair-proteins.faa"), proteins.read_bytes() + transdecoder_proteins)
    fasta.extract(proteins, fasta.read_names(f("broken_ref.txt")), f("broken_ref.faa"))
    hits = f("broken_cds.blastp")
    _predict(config, tools, f("broken_cds.fa"), f("broken_ref.faa"), "broken_ref", hits)
    hit_names = {line.split()[0] for line in hits.read_text().splitlines() if line.strip()}
    bed = f("broken_cds.fa.transdecoder.bed")
    if not nonempty(bed):
        output.touch()
        return output

    def repairs():
        with bed.open() as table:
            for line in table:
                columns = line.split("\t")
                if len(columns) < 8 or "ORF_type:internal" in columns[3]:
                    continue
                match = re.search(r"ID=(\S+);GENE", columns[3])
                if match and match.group(1) in hit_names:
                    yield f"{columns[0]} {columns[6]} {columns[7]}"

    return write_lines(output, repairs())
