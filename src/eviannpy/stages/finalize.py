from dataclasses import replace
from itertools import groupby
from pathlib import Path

from ..driver import nonempty
from ..io.annotation import features, read_features, write_lines
from ..tools import Tools
from .common import Inputs, gffread, write_bytes, write_ids


def loci(config: Inputs, tools: Tools) -> None:
    f = config.file
    standard = write_bytes(f("k.std.gff"), gffread(tools, "-F", f("k.gff")))

    def cds_intervals():
        for row in features(gffread(tools, "--tlf", stdin=standard).decode().splitlines()):
            attrs = row.attrs
            if not (bounds := attrs.get("CDS")):
                continue
            start, end = map(int, bounds.split(":"))
            margin = 0 if end - start <= 16 else 8
            yield replace(row, start=start + margin, end=end - margin).with_gff_attributes(ID=attrs["ID"])

    intervals = write_lines(Path("cds-intervals.gff"), cds_intervals())
    clustered = gffread(tools, "--cluster-only", stdin=intervals)
    mapping = write_lines(f("locus_transcripts"), (
        f"{row.attrs['ID'].removeprefix('R')} {row.attrs['transcripts']}"
        for row in features(clustered.decode().splitlines()) if row.kind == "locus"
    ))
    reassigned = tools.perl("reassign_transcripts.pl", mapping, stdin=standard)
    combined = gffread(tools, "-F", "--keep-exon-attrs", "--keep-genes", "--sort-alpha",
                       "-", f("u.gff"), stdin=reassigned)
    write_lines(f("gff"), _add_feature_ids(combined.decode().splitlines()))


def _add_feature_ids(lines):
    previous = None
    for line in lines:
        if line.startswith("#"):
            yield "# EviAnn automated annotation" if line.startswith("# gffread") else line
            continue
        row = line.split("\t")
        if len(row) != 9:
            continue
        if row[2] != previous:
            count = 1
        if row[8].startswith("Parent="):
            line += f";ID={row[8][7:]}:{row[2]}:{count}"
            count += 1
        yield line
        previous = row[2]


def pseudogenes(config: Inputs, tools: Tools) -> None:
    f = config.file
    proteins = f("proteins.fasta")
    tools.run("gffread", "-S", "-g", config.genome, "-y", proteins, f("gff"))
    parents = (row.attrs["Parent"] for row in read_features(f("gff")) if row.kind == "exon")
    counts = [(tid, sum(1 for _ in rows)) for tid, rows in groupby(parents)]
    per_gene = {}
    for tid, count in counts:
        gene = tid.split("-", 1)[0]
        per_gene[gene] = max(per_gene.get(gene, 0), count)
    multi = write_ids(Path("multi-exon-ids.txt"), {tid for tid, count in counts if count > 1})
    single = write_ids(Path("single-exon-ids.txt"), {tid for tid, _ in counts if per_gene[tid.split("-", 1)[0]] == 1})
    mex, sex = f("proteins.mex.fasta"), f("proteins.sex.fasta")
    tools.run("ufasta", "extract", "-f", multi, stdin=proteins, stdout=mex)
    tools.run("ufasta", "extract", "-f", single, stdin=proteins, stdout=sex)
    if not (nonempty(mex) and nonempty(sex)):
        write_bytes(f("pseudo_label.gff"), f("gff").read_bytes())
        return
    db = f("proteins.mex")
    tools.run("makeblastdb", "-dbtype", "prot", "-input_type", "fasta", "-in", mex, "-out", db)
    hits = f("sex2mex.blastp")
    tools.run("blastp", "-db", db, "-query", sex, "-out", hits, "-evalue", "0.000001", "-outfmt",
              "6 qseqid qlen length pident bitscore sseqid", "-num_alignments", 5, "-seg", "yes",
              "-soft_masking", "true", "-lcase_masking", "-max_hsps", 1, "-num_threads", config.threads)
    marked = set()
    with hits.open() as stream:
        for line in stream:
            query, qlen, length, identity, _, target = line.split()
            query_gene, target_gene = query.split("-", 1)[0], target.split("-", 1)[0]
            if float(identity) > 95 and int(length) / (int(qlen) + 1) > 0.95 and query_gene != target_gene:
                marked.add(query_gene)
    write_lines(f("pseudo_label.gff"), _label_pseudogenes(f("gff"), marked))


def _label_pseudogenes(path: Path, marked: set[str]):
    retain_cds = True
    with path.open() as stream:
        for line in stream:
            line = line.rstrip("\n")
            if line.startswith("#") or not line:
                yield line
                continue
            row = line.split("\t")
            if row[2] in {"gene", "mRNA"}:
                locus = row[8].split(";", 1)[0].split("-", 1)[0][3:]
                retain_cds = locus not in marked
                if not retain_cds:
                    line = line.replace("gene_biotype=protein_coding", "gene_biotype=processed_pseudogene") + ";pseudo=true"
            if row[2] != "CDS" or retain_cds:
                yield line


def build(config: Inputs, tools: Tools) -> None:
    f = config.file
    tools.run("gffread", "-S", "-g", config.genome, "-y", f("proteins.fasta"), "-w",
              f("transcripts.fasta"), f("pseudo_label.gff"))


def functional(config: Inputs, tools: Tools, reference: Path) -> None:
    f = config.file
    tools.run("makeblastdb", "-in", reference, "-input_type", "fasta", "-dbtype", "prot", "-out", "uniprot")
    hits = f("maker2uni.blastp")
    tools.run("blastp", "-db", "uniprot", "-query", f("proteins.fasta"), "-out", hits, "-evalue", "0.000001",
              "-outfmt", 6, "-num_alignments", 1, "-seg", "yes", "-soft_masking", "true", "-lcase_masking",
              "-max_hsps", 1, "-num_threads", config.threads)
    for suffix, helper in (
        ("pseudo_label.gff", "my_maker_functional_gff"),
        ("proteins.fasta", "my_maker_functional_fasta"),
        ("transcripts.fasta", "my_maker_functional_fasta"),
    ):
        tools.perl(helper, reference, hits, f(suffix), stdout=f(f"functional_note.{suffix}"))


def add_external(config: Inputs, tools: Tools, extra: Path, functional_annotation: bool) -> None:
    prefix = "functional_note.pseudo_label" if functional_annotation else "pseudo_label"
    tools.perl("add_features.pl", config.file(f"{prefix}.gff"), extra,
               stdout=config.file(f"{prefix}.extra.gff"))
