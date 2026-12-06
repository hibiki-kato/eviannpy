from collections.abc import Iterable, Iterator
from dataclasses import dataclass, replace
from pathlib import Path
import re


_GTF_ATTRIBUTE = re.compile(r'([\w.-]+)\s+"((?:[^"\\]|\\.)*)"\s*;?')
TRANSCRIPT_TYPES = frozenset({"transcript", "mRNA", "lnc_RNA", "primary_transcript"})


def attributes(text: str) -> dict[str, str]:
    if "=" not in text.split(";", 1)[0]:
        return dict(_GTF_ATTRIBUTE.findall(text))
    return dict(part.split("=", 1) for part in text.split(";") if "=" in part)


@dataclass(frozen=True)
class Feature:
    seqid: str
    source: str
    kind: str
    start: int
    end: int
    score: str
    strand: str
    phase: str
    annotation: str

    @classmethod
    def parse(cls, line: str) -> "Feature":
        seqid, source, kind, start, end, score, strand, phase, annotation = (
            line.rstrip("\r\n").split("\t", 8)
        )
        return cls(seqid, source, kind, int(start), int(end), score, strand, phase, annotation)

    def __str__(self) -> str:
        return "\t".join(
            (self.seqid, self.source, self.kind, str(self.start), str(self.end),
             self.score, self.strand, self.phase, self.annotation)
        )

    @property
    def attrs(self) -> dict[str, str]:
        return attributes(self.annotation)

    def with_gff_attributes(self, **values: str) -> "Feature":
        return replace(self, annotation=";".join(f"{key}={value}" for key, value in values.items()))


def features(lines: Iterable[str]) -> Iterator[Feature]:
    for line in lines:
        if line.startswith("##FASTA"):
            break
        if line.strip() and not line.startswith("#"):
            yield Feature.parse(line)


def read_features(path: Path) -> Iterator[Feature]:
    with path.open() as stream:
        yield from features(stream)


def write_lines(path: Path, lines: Iterable[object]) -> Path:
    with path.open("w") as stream:
        for line in lines:
            print(line, file=stream)
    return path
