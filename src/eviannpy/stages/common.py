from dataclasses import dataclass
from enum import Enum, auto
from pathlib import Path

from ..integrate.candidates import read_candidates
from ..integrate.combine import combine as combine_annotations
from ..io.annotation import read_features, write_lines
from ..model import Transcript
from ..tools import Tools


class EvidenceMode(Enum):
    PROTEIN_ONLY = auto()
    PROTEIN_AND_EXTERNAL_CDS = auto()
    EXTERNAL_CDS_ONLY = auto()

    @property
    def runs_snap(self) -> bool:
        return self is not EvidenceMode.PROTEIN_AND_EXTERNAL_CDS


@dataclass(frozen=True)
class EvidenceInputs:
    genome: Path
    proteins: Path | None
    threads: int
    max_intron: int

    def file(self, ext: str) -> Path:
        return self.genome.with_name(f"{self.genome.name}.{ext}")

    @property
    def unique_proteins(self) -> Path:
        return Path(f"{self.proteins.name if self.proteins else ''}.uniq")

    @property
    def protein_alignment(self) -> Path:
        return self.file(f"{self.unique_proteins}.palign.gff")


@dataclass(frozen=True)
class Inputs(EvidenceInputs):
    min_prot: int
    lnc_min_tpm: float
    partial: bool
    mito: Path
    external: Path | None
    mode: EvidenceMode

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
    pools: dict[str, Transcript] | None = None, supporting: dict[str, frozenset[str]] | None = None,
) -> None:
    if not pools:
        matches = Path("cds-candidates.trmap")
        tools.run("trmap", alignments, annotation, stdout=matches)
        pools = read_candidates(matches)
    names = names_table(config.file("all.combined.gtf"), Path("original-names.txt"))
    combine(config, alignments, annotation, config.file("coding.pwm"),
            config.file("fixed_cds.txt"), names, proteins, pools, supporting)


def combine(
    config: Inputs, alignments: Path, annotation: Path, pwm: Path,
    repaired: Path, names: Path | None = None, proteins: Path | None = None,
    pools: dict[str, Transcript] | None = None, supporting: dict[str, frozenset[str]] | None = None,
) -> None:
    original = {} if names is None else dict(line.split() for line in names.read_text().splitlines())
    outputs = ("k.gff", "u.gff", "unused_proteins.gff")
    temporary = [config.file(suffix + ".tmp") for suffix in outputs]
    combine_annotations(alignments, annotation, config.genome, config.mito, pwm, repaired, *temporary,
                        names=original, proteins=proteins, partial=bool(proteins and config.partial),
                        min_tpm=config.lnc_min_tpm, pools=pools, supporting=supporting)
    for path, suffix in zip(temporary, outputs):
        path.replace(config.file(suffix))
