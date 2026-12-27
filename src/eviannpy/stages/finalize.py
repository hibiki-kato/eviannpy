from collections import Counter
from dataclasses import dataclass, field, replace
from itertools import groupby
from pathlib import Path
import gzip
import shutil
import tempfile

from ..driver import nonempty
from ..io import fasta
from ..io.annotation import Feature, features, read_features, write_lines
from ..tools import Tools
from .common import Inputs, gffread, write_bytes, write_ids
from .functional_notes import add_features, write_notes


_SWISSPROT_URL = "https://ftp.uniprot.org/pub/databases/uniprot/knowledgebase/complete/uniprot_sprot.fasta.gz"


def swissprot_reference(tools: Tools, root: Path, supplied: Path | None) -> Path:
    if supplied is not None:
        return supplied.resolve()
    database = root / "uniprot_sprot.fasta"
    if nonempty(database):
        return database
    try:
        with tempfile.TemporaryDirectory(prefix="swissprot.", dir=root) as staging:
            directory = Path(staging)
            tools.run("wget", _SWISSPROT_URL, cwd=directory)
            archive = directory / "uniprot_sprot.fasta.gz"
            expanded = directory / database.name
            with gzip.open(archive, "rb") as source, expanded.open("wb") as output:
                shutil.copyfileobj(source, output)
            if not nonempty(expanded):
                raise ValueError("Empty Swiss-Prot FASTA")
            expanded.replace(database)
    except (OSError, EOFError, RuntimeError, ValueError) as error:
        raise RuntimeError("Downloading UniProt database failed, please obtain it manually") from error
    return database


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
    reassigned = write_lines(Path("reassigned.gff"), reassign_loci(standard, mapping))
    combined = gffread(tools, "-F", "--keep-exon-attrs", "--keep-genes", "--sort-alpha",
                       "-", f("u.gff"), stdin=reassigned)
    write_lines(f("gff"), _add_feature_ids(combined.decode().splitlines()))


@dataclass
class RegroupedGene:
    """A gene made in the loci stage from finished mRNAs whose CDSs overlap. It can join several genes of ``merge``."""

    source: Feature
    start: int
    end: int
    features: list[Feature] = field(default_factory=list)


def reassign_loci(coding: Path, mapping: Path):
    """Move the mRNAs named in ``mapping`` to their new gene, and write a gene line over each group.

    ``coding`` comes from ``gffread -F``, which puts ID first and geneID next to last in an mRNA's attributes.
    """
    assigned = {}
    for line in mapping.read_text().splitlines():
        locus, members = line.split()
        assigned.update((member, locus) for member in members.split(","))
    count = Counter()
    loci: dict[str, RegroupedGene] = {}
    locus = tid = ""
    with coding.open() as source:
        for line in source:
            if line.startswith("#") or not line.strip():
                yield line.rstrip("\n")
                continue
            row = Feature.parse(line)
            if "_lncRNA" in row.annotation:
                yield row
            elif row.kind in {"mRNA", "transcript"}:
                attrs = row.attrs
                if not row.annotation.startswith(f"ID={attrs.get('ID')};evidence_protein_id"):
                    continue
                tid = attrs["ID"]
                locus = assigned.get(tid, tid)
                if tid in assigned:
                    count[locus] += 1
                    tid = f"{locus}-mRNA-{count[locus]}"
                    parts = row.annotation.split(";")
                    parts[0] = f"ID={tid}"
                    parts.insert(1, f"Parent={locus}")
                    parts[-2] = f"geneID={locus}"
                    row = replace(row, annotation=";".join(parts))
                region = loci.setdefault(locus, RegroupedGene(row, row.start if locus != tid else 0, row.end))
                region.start = min(region.start, row.start)
                region.end = max(region.end, row.end)
                region.features.append(row)
            elif row.kind != "gene" and locus in loci:
                loci[locus].features.append(row.with_gff_attributes(Parent=tid))
    for locus, region in loci.items():
        model = region.source
        yield "\t".join((
            model.seqid, model.source, "gene", str(region.start) if region.start else "",
            str(region.end), ".", model.strand, ".", f"ID={locus};geneID={locus};gene_biotype=protein_coding",
        ))
        yield from region.features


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
    fasta.extract(proteins, fasta.read_names(multi), mex)
    fasta.extract(proteins, fasta.read_names(single), sex)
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
    fasta_outputs = tuple((f(suffix), f(f"functional_note.{suffix}"))
                          for suffix in ("proteins.fasta", "transcripts.fasta"))
    write_notes(reference, hits, f("pseudo_label.gff"), f("functional_note.pseudo_label.gff"), fasta_outputs)


def add_external(config: Inputs, extra: Path, functional_annotation: bool) -> None:
    prefix = "functional_note.pseudo_label" if functional_annotation else "pseudo_label"
    write_lines(config.file(f"{prefix}.extra.gff"), add_features(config.file(f"{prefix}.gff"), extra))
