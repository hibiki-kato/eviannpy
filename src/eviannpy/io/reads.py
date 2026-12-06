from dataclasses import dataclass
from pathlib import Path
import gzip


_READ_COUNTS = {
    "fastq": (1, 2),
    "fasta": (1, 2),
    "bam": (1,),
    "bam_isoseq": (1,),
    "isoseq": (1,),
    "mix": (3,),
    "bam_mix": (2,),
}


@dataclass(frozen=True)
class Library:
    number: int
    kind: str
    paths: tuple[Path, ...]

    @property
    def prefix(self) -> str:
        return f"tissue{self.number}"

    @property
    def short_reads(self) -> bool:
        return self.kind in {"fastq", "fasta", "mix"}

    @property
    def mixed(self) -> bool:
        return self.kind in {"mix", "bam_mix"}


def load_manifest(path: Path) -> list[Library]:
    libraries = []
    for lineno, line in enumerate(path.read_text().splitlines(), 1):
        items = line.split()
        if not items:
            continue
        if line.lstrip().startswith((">", "@")):
            raise ValueError(f"{path}:{lineno}: expected read filenames and a library type")
        kind = items.pop() if items[-1] in _READ_COUNTS else "fastq"
        if len(items) not in _READ_COUNTS[kind]:
            raise ValueError(f"{path}:{lineno}: invalid number of files for {kind}")
        paths = tuple((path.parent / item).resolve() for item in items)
        for source in paths:
            if not source.is_file() or not source.stat().st_size:
                raise ValueError(f"{path}:{lineno}: input is empty or missing: {source}")
        libraries.append(Library(len(libraries) + 1, kind, paths))
    if not libraries:
        raise ValueError(f"The RNA manifest {path} has no libraries")
    return libraries


def first_base(path: Path) -> bytes:
    with path.open("rb") as raw:
        magic = raw.read(2)
        raw.seek(0)
        if magic == b"\x1f\x8b":
            with gzip.GzipFile(fileobj=raw) as compressed:
                return compressed.read(1)
        return raw.read(1)


def fasta_sequences(path: Path) -> dict[str, bytes]:
    result = {}
    name = None
    sequence = []
    with path.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if name is not None:
                    result[name] = b"".join(sequence)
                name = line[1:].split()[0].decode()
                sequence.clear()
            elif name is not None:
                sequence.append(line.rstrip(b"\r\n"))
    if name is not None:
        result[name] = b"".join(sequence)
    return result
