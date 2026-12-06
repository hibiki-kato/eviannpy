from dataclasses import dataclass
from pathlib import Path

from ..io.annotation import read_features, write_lines
from ..tools import Tools


@dataclass(frozen=True)
class Inputs:
    genome: Path
    proteins: Path | None
    threads: int
    max_intron: int
    min_prot: int
    lnc_min_tpm: float
    partial: bool
    mito: Path
    external: Path | None

    def file(self, ext: str) -> Path:
        return self.genome.with_name(f"{self.genome.name}.{ext}")

    @property
    def unique_proteins(self) -> Path:
        return Path(f"{self.proteins.name if self.proteins else ''}.uniq")

    @property
    def protein_alignment(self) -> Path:
        return self.file(f"{self.unique_proteins}.palign.gff")

    @property
    def cds_proteins(self) -> Path:
        return Path(f"{self.proteins.name if self.proteins else ''}.cds")


def compare(tools: Tools, reference: Path, query: Path, prefix: Path) -> Path:
    tools.run("gffcompare", "-T", "-o", prefix, "-r", reference, query)
    return prefix.with_suffix(prefix.suffix + ".annotated.gtf")


def gffread(tools: Tools, *args: object, stdin: Path | bytes | None = None) -> bytes:
    return tools.run("gffread", *args, stdin=stdin)


def write_bytes(path: Path, data: bytes) -> Path:
    path.write_bytes(data)
    return path


def ids(path: Path, keys: str, *codes: str) -> set[str]:
    found = set()
    for row in read_features(path):
        attr = row.attrs
        if keys in attr and (not codes or attr.get("class_code") in codes):
            found.add(attr[keys])
    return found


def write_ids(path: Path, values: set[str]) -> Path:
    return write_lines(path, sorted(values))


def names_table(gtf: Path, output: Path) -> Path:
    def mappings():
        for row in read_features(gtf):
            attr = row.attrs
            if row.kind == "transcript" and "oId" in attr:
                yield f"{attr['transcript_id']} {attr['oId']}"
    return write_lines(output, mappings())


def final_combine(
    config: Inputs, tools: Tools, alignments: Path, annotation: Path, proteins: Path,
) -> None:
    names = names_table(config.file("all.combined.gtf"), Path("original-names.txt"))
    combine(config, tools, alignments, annotation, config.file("coding.pwm"),
            config.file("fixed_cds.txt"), names, proteins)


def combine(
    config: Inputs, tools: Tools, alignments: Path, annotation: Path, pwm: Path,
    repaired: Path, names: Path | None = None, proteins: Path | None = None,
) -> None:
    args = [
        "--prefix", config.genome, "--annotated", annotation,
        "--genome", config.genome, "--mito", config.mito,
        "--pwms", pwm, "--transdecoder", repaired,
    ]
    if proteins is not None:
        args.extend(("--names", names, "--final_pass", "--proteins", proteins,
                     "--output_partial", int(config.partial), "--lncrnamintpm", config.lnc_min_tpm))
    tools.perl("combine_gene_protein_gff.pl", *args, stdin=alignments, stdout=Path("combine.out"))
    for suffix in ("k.gff", "u.gff", "unused_proteins.gff"):
        config.file(suffix + ".tmp").replace(config.file(suffix))
