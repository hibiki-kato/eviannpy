from dataclasses import replace
from pathlib import Path
import re

from ..io.annotation import Feature, features, read_features, write_lines
from ..tools import Tools
from . import readthrough, splice_models
from .common import Inputs, compare, gffread, ids, write_bytes, write_ids


_RELIABLE_MATCH = re.compile(
    r'^transcript_id "(\S+)"; gene_id "\S+"; xloc "\S+"; cmp_ref "(\S+)"; class_code "([k=c])"; tss_id'
)


def prepare_transcripts(config: Inputs, tools: Tools, palign: Path) -> Path:
    f = config.file
    merged = f("merged.gtf")
    annotated = compare(tools, palign, merged, f("protref"))
    strands = {
        row.attrs["transcript_id"]: row.strand
        for row in read_features(annotated) if row.kind == "transcript"
    }
    reversed_tlf = (
        replace(row, strand="-" if row.strand == "+" else "+")
        for row in features(gffread(tools, "--tlf", merged).decode().splitlines())
        if row.strand != "." and row.attrs.get("exonCount") == "1"
    )
    reversed_input = write_lines(Path("opposite.tlf"), reversed_tlf)
    reversed_gtf = write_bytes(f("merged.rev.gtf"), gffread(tools, "-T", stdin=reversed_input))
    reversed_hits = compare(tools, palign, reversed_gtf, f("protref.rev"))
    flipped = ids(reversed_hits, "transcript_id", "=", "k")
    write_ids(f("misoriented_transcripts.txt"), flipped)

    def oriented():
        for row in read_features(merged):
            tid = row.attrs["transcript_id"]
            strand = row.strand
            if tid in flipped:
                strand = "-" if strand == "+" else "+"
            elif strand == ".":
                strand = strands.get(tid, ".")
            if strand != ".":
                yield replace(row, strand=strand)

    clean = write_lines(f("gtf.tmp"), oriented())
    single_tlf = (
        row for row in features(gffread(tools, "--tlf", clean).decode().splitlines())
        if row.attrs.get("exonCount") == "1"
    )
    single_source = write_lines(Path("single.tlf"), single_tlf)
    single = write_bytes(f("sex.gtf.tmp"), gffread(tools, "-T", stdin=single_source))
    multi = write_bytes(f("mex.gtf.tmp"), gffread(tools, "-U", clean))
    single_hits = compare(tools, multi, single, f("sex"))
    keep = write_ids(Path("single-keep.txt"), ids(single_hits, "transcript_id", "e", "m", "i", "p", "u", "x"))
    keep_gtf = write_bytes(Path("single-keep.gtf"), gffread(tools, "-T", "--ids", keep, single))
    write_bytes(f("gtf"), gffread(tools, "-T", multi, keep_gtf))
    return compare(tools, palign, f("gtf"), f("protref"))


def first_pass_references(config: Inputs, tools: Tools) -> None:
    f = config.file
    write_lines(f("utrs.gff"), readthrough.utr_transcripts(f("k.gff")))

    def cds_exons():
        for row in read_features(f("k.gff")):
            if row.kind == "mRNA":
                attr = row.attrs
                parent = f"{attr['evidence_transcript_id']}:{attr['evidence_protein_id']}"
            elif row.kind == "CDS":
                yield row.with_gff_attributes(Parent=parent)
                yield replace(row, kind="exon").with_gff_attributes(Parent=parent)

    source = write_lines(Path("cds-exons.gff"), cds_exons())
    converted = features(gffread(tools, "-F", stdin=source).decode().splitlines())
    write_lines(
        f("cds.gff"), (replace(row, kind="gene") if row.kind == "transcript" else row for row in converted),
    )


def intron_sites(rows):
    for row in rows:
        attr = row.attrs
        for junction in attr.get("exons", "").split("-")[1:-1]:
            left, right = map(int, junction.split(","))
            right -= 1
            donor, acceptor = (left, right) if row.strand == "+" else (right, left)
            yield row.seqid, donor, acceptor, row.strand, (right - left) / 2


def train_splice_models(config: Inputs, tools: Tools, genome: dict[str, bytes]) -> None:
    f = config.file
    coding = features(gffread(tools, "-F", "--tlf", f("k.gff")).decode().splitlines())
    complete_matches = (
        row for row in coding
        if row.attrs.get("class") == "=" and row.attrs.get("evidence") == "complete"
    )
    positive = {}
    for seqid, donor, acceptor, strand, half in intron_sites(complete_matches):
        positive["don", seqid, donor, strand] = half
        positive["acc", seqid, acceptor, strand] = half
    write_lines(f("num_introns.txt"), [len(positive)])
    _train(config, genome, "coding", positive)
    if not list(Path().glob("tissue[1-9]*.bam.sorted.bam.gtf")):
        f("neg.pwm").touch()
        return

    transcripts = features(gffread(tools, "--tlf", f("gtf")).decode().splitlines())
    known = set()
    for seqid, donor, acceptor, strand, _ in intron_sites(transcripts):
        known.add(("don", seqid, donor, strand))
        known.add(("acc", seqid, acceptor, strand))
    negative = {}
    with f("junc.bed").open() as bed:
        for line in bed:
            seqid, start, end, _, count, strand = line.split()
            if strand == "." or int(count) > 2:
                continue
            left, right = int(start), int(end)
            donor, acceptor = (left, right) if strand == "+" else (right, left)
            donor_key = ("don", seqid, donor, strand)
            acceptor_key = ("acc", seqid, acceptor, strand)
            half = (right - left) / 2
            if donor_key not in known:
                negative[donor_key] = half
            if acceptor_key not in known:
                negative[acceptor_key] = half
            if donor_key not in known and acceptor_key not in known:
                negative["pair", seqid, donor, acceptor, strand] = half
    _train(config, genome, "neg", negative)


def _train(config: Inputs, genome: dict[str, bytes], label: str, sites: dict) -> None:
    with config.file(f"{label}.pwm").open("w") as output, config.file(f"{label}.pwm.err").open("w") as diagnostics:
        splice_models.train(genome, sites, output, diagnostics)


def splice_filter(config: Inputs, tools: Tools, annotated: Path, palign: Path, genome: dict[str, bytes]) -> Path:
    f = config.file
    source = write_bytes(Path("oriented.gff"), gffread(tools, "-F", f("gtf")))
    with f("transcript_splice_scores.txt").open("w") as output, f("transcript_splice_scores.err").open("w") as diag:
        splice_models.score(source, genome, f("coding.pwm"), f("neg.pwm"), output, diag)
    reliable = (" ".join(match.groups()) for row in read_features(annotated)
                if (match := _RELIABLE_MATCH.match(row.annotation)))
    write_lines(f("reliable_transcripts_proteins.txt"), reliable)
    first = compare(tools, palign, f("utrs.gff"), f("readthrough1"))
    second = compare(tools, f("cds.gff"), f("utrs.gff"), f("readthrough2"))
    detected = (
        set(readthrough.detect_exons(palign, first))
        | set(readthrough.detect_exons(f("cds.gff"), second))
    )
    trimmed = write_lines(Path("trimmed.gtf"), readthrough.remove_exons(f("gtf"), sorted(detected)))
    refs = write_lines(Path("readthrough-matches.gtf"), _rename_readthrough(first))
    tlf = gffread(tools, "--tlf", stdin=refs.read_bytes() + trimmed.read_bytes())
    rows = features(tlf.decode().splitlines())
    with f("WAM_THRESHOLD.txt").open("w") as cutoff:
        filtered_tlf = splice_models.filter_transcripts(rows, int(f("num_introns.txt").read_text()),
                                                       f("transcript_splice_scores.txt"),
                                                       f("reliable_transcripts_proteins.txt"), cutoff)
        filtered = write_lines(Path("splice-filtered.tlf"), filtered_tlf)
    result = write_bytes(f("spliceFiltered.gtf"), gffread(tools, "-T", stdin=filtered))
    if result.stat().st_size == 0:
        raise RuntimeError("Transcript file is empty after splice filtering")
    return result


def _rename_readthrough(annotated: Path):
    replacement = None
    for row in read_features(annotated):
        if row.kind == "transcript":
            a = row.attrs
            replacement = None
            if a.get("class_code") == "=":
                parts = a["transcript_id"].split(":")
                if len(parts) >= 3:
                    replacement = f"{parts[0]}.{parts[-1][-2:]}:{parts[1]}:{parts[2][:-3]}"
        if replacement and row.kind in {"transcript", "exon"}:
            yield replace(row, annotation=f'transcript_id "{replacement}"; gene_id "{replacement}"')
