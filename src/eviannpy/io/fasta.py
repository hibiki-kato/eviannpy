"""FASTA operations that EviAnn delegates to its compiled ``ufasta`` tool.

They reproduce the ``ufasta`` output byte for byte, with two exceptions:
they accept a file whose last line has no newline, and a record name ends
at any whitespace, including the carriage return of a CRLF header, as in
the aligners. A name is the text between ``>`` and that whitespace,
possibly empty. Sequence lengths count every byte of a sequence line except
the newline, so carriage returns and embedded blanks count.
"""

from collections.abc import Iterable, Iterator
from pathlib import Path
import re


_NAME = re.compile(rb"\S*")


def _lines(path: Path) -> Iterator[bytes]:
    with path.open("rb") as stream:
        for line in stream:
            yield line[:-1] if line.endswith(b"\n") else line


def _name(header: bytes) -> bytes:
    return _NAME.match(header, 1).group()


def sizes(path: Path) -> list[tuple[str, int]]:
    """``ufasta sizes -H``: name and length of each record."""
    result = []
    name = None
    length = 0
    for line in _lines(path):
        if line.startswith(b">"):
            if name is not None:
                result.append((name.decode(), length))
            name, length = _name(line), 0
        else:
            length += len(line)
    if name is not None:
        result.append((name.decode(), length))
    return result


def total_length(path: Path) -> int:
    """The total that ``ufasta n50 -S`` reports."""
    return sum(length for _, length in sizes(path))


def one_line(path: Path) -> Iterator[str]:
    """``ufasta one``: each record as its header line and one sequence line.

    Lines before the first header pass through unchanged.
    """
    sequence = None
    for line in _lines(path):
        if line.startswith(b">"):
            if sequence is not None:
                yield b"".join(sequence).decode()
            yield line.decode()
            sequence = []
        elif sequence is None:
            yield line.decode()
        else:
            sequence.append(line)
    if sequence is not None:
        yield b"".join(sequence).decode()


def extract(path: Path, names: Iterable[str], output: Path) -> Path:
    """``ufasta extract -f``: copy the records with the given names, in input order.

    Lines before the first header pass through unchanged.
    """
    wanted = {name.encode() for name in names}
    keep = True
    with path.open("rb") as stream, output.open("wb") as out:
        for line in stream:
            if line.startswith(b">"):
                keep = _name(line.rstrip(b"\n")) in wanted
            if keep:
                out.write(line)
    return output


def read_names(path: Path) -> list[str]:
    """Names in a ``ufasta extract -f`` list file, separated by any whitespace."""
    return path.read_text().split()
