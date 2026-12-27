from dataclasses import dataclass
from enum import Enum, auto
from pathlib import Path

from ..integrate.candidates import read_candidates
from ..integrate.combine import Annotation, CombineInputs, combine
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


def combine_pass(config: Inputs, name: str, alignments: Path, annotation: Path,
                 coding_model: Path | None = None) -> Annotation:
    """An intermediate combine pass. Its files carry the pass name, so no later pass overwrites them."""
    output = Annotation(Path(f"{name}.coding.gff"), Path(f"{name}.noncoding.gff"), Path(f"{name}.unused-proteins.gff"))
    return combine(CombineInputs(alignments, annotation, config.genome, config.mito, coding_model), output)


def final_combine(
    config: Inputs, tools: Tools, *, transcripts: Path, alignments: Path, annotation: Path, proteins: Path,
    coding_model: Path, repaired_cds: Path,
    pools: dict[str, Transcript] | None = None, consumed: dict[str, frozenset[str]] | None = None,
) -> None:
    """The combine pass that writes the stage's ``k.gff`` (coding) and ``u.gff`` (noncoding)."""
    if not pools:
        matches = Path("cds-candidates.trmap")
        tools.run("trmap", alignments, annotation, stdout=matches)
        pools = read_candidates(matches)
    names = names_table(transcripts, Path("original-names.txt"))
    result = combine(CombineInputs(
        alignments, annotation, config.genome, config.mito, coding_model, repaired_cds,
        names=dict(line.split() for line in names.read_text().splitlines()), proteins=proteins,
        partial=config.partial, min_tpm=config.lnc_min_tpm, pools=pools, consumed=consumed or {},
    ), Annotation(Path("final.coding.gff"), Path("final.noncoding.gff"), Path("final.unused-proteins.gff")))
    # In ab_initio these names are links to the merge stage's files: replace the links, do not write through them.
    result.coding.replace(config.file("k.gff"))
    result.noncoding.replace(config.file("u.gff"))
