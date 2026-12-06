from bisect import bisect_right
from collections import defaultdict
from pathlib import Path
import re

from ..io.annotation import Feature, read_features


_SWISSPROT = re.compile(r"^>(\S+)\s+(.*?)\s+OS=(.*?)\s+(?:OX=\S+\s+)?(?:GN=(.*?)\s+)?PE=")
_UNIREF = re.compile(r"^>(\S+)\s+(.*?)\s+n=\S+\s+Tax=(.*?)\s+(?:RepID=(\S+))?")
_GFF_PUNCTUATION = str.maketrans(";=%&", "....")
_UNKNOWN = "function unknown"


def _descriptions(path: Path) -> dict[str, tuple[str, str, str]]:
    descriptions = {}
    with path.open() as fasta:
        for line in fasta:
            if not line.startswith(">"):
                continue
            match = _SWISSPROT.match(line) or _UNIREF.match(line)
            if match:
                identity, description, organism, name = match.groups()
            else:
                identity, *words = line[1:].split()
                name, description, organism = identity, " ".join(words), ""
            descriptions[identity] = (name or "", description, organism)
    return descriptions


def _format_note(fields: tuple[str, str, str], *, gff: bool) -> str:
    name, description, organism = fields
    prefix = "Similar to " if name or description else ""
    species = f"({organism})" if organism else ""
    by_name = f"{name}{': ' if gff else ' '}" if name else ""
    by_description = f"{description} " if description else ""
    return prefix + by_name + by_description + species


def _gff_notes(gff: Path, output: Path, descriptions: dict, hits: dict[str, str]) -> None:
    parents = {row.attrs["ID"]: row.attrs.get("Parent") for row in read_features(gff) if row.kind == "mRNA"}
    annotations = {}
    for query, target in hits.items():
        fields = descriptions.get(target)
        note = _format_note(fields, gff=True) if fields else ""
        annotations.setdefault(query, note)
        parent = parents.get(query)
        if parent:
            annotations.setdefault(parent, note)
    with gff.open() as stream, output.open("w") as result:
        for line in stream:
            row = line.rstrip("\n")
            if not line.startswith("#") and line.count("\t") >= 8:
                feature = Feature.parse(line)
                if feature.kind in {"mRNA", "gene"}:
                    note = annotations.get(feature.attrs.get("ID")) or _UNKNOWN
                    row = f"{row.removesuffix(';')};Note={note.translate(_GFF_PUNCTUATION)};"
            print(row, file=result)


def _fasta_notes(fasta: Path, output: Path, descriptions: dict, hits: dict[str, str]) -> None:
    with fasta.open() as stream, output.open("w") as result:
        for line in stream:
            if not line.startswith(">"):
                result.write(line)
                continue
            identity, *values = line[1:].split()
            description = descriptions.get(hits.get(identity))
            note = (_format_note(description, gff=False) if description else "") or _UNKNOWN
            molecule = values[0] if values else ""
            print(f'>{identity} {molecule} Name:"{note}" ' + " ".join(values[1:]), file=result)


def write_notes(reference: Path, blast: Path, gff: Path, gff_output: Path,
                fasta_outputs: tuple[tuple[Path, Path], ...]) -> None:
    descriptions = _descriptions(reference)
    hits = {}
    with blast.open() as stream:
        for line in stream:
            fields = line.split()
            if len(fields) >= 2:
                hits.setdefault(fields[0], fields[1])
    _gff_notes(gff, gff_output, descriptions, hits)
    for source, output in fasta_outputs:
        _fasta_notes(source, output, descriptions, hits)


def _key(row: Feature) -> tuple[str, int, bool]:
    return row.seqid, row.start, row.strand != "+"


def add_features(annotation: Path, external: Path):
    groups = defaultdict(list)
    intervals = defaultdict(list)
    current = None
    with annotation.open() as stream:
        for line in stream:
            if line.startswith("#"):
                yield line.rstrip("\n")
                continue
            if not line.strip():
                continue
            row = Feature.parse(line)
            if row.kind == "gene":
                current = _key(row)
                intervals[row.seqid, row.strand].append((row.start, row.end))
            if current is not None:
                groups[current].append(row)

    bounds = {}
    for identity, spans in intervals.items():
        starts, ends = [], []
        for start, end in sorted(spans):
            starts.append(start)
            ends.append(max(end, ends[-1]) if ends else end)
        bounds[identity] = starts, ends
    gene = None
    for row in read_features(external):
        if row.kind == "gene":
            starts, ends = bounds.get((row.seqid, row.strand), ((), ()))
            stop = bisect_right(starts, row.end)
            gene = None if stop and ends[stop - 1] >= row.start else row
            if gene is not None:
                groups[_key(gene)].append(gene)
        elif gene is not None and (row.seqid, row.strand) == (gene.seqid, gene.strand):
            if gene.start <= row.start <= row.end <= gene.end:
                groups[_key(gene)].append(row)
    for identity in sorted(groups):
        yield from groups[identity]
