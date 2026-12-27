from collections import Counter, defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import replace
from pathlib import Path
import re

from ..io import fasta
from ..io.annotation import Feature
from ..io.reads import Library, first_base
from ..tools import SORT_ENV, Tools
from .common import EvidenceInputs, write_lines


_CIGAR = re.compile(r"(\d+)([A-Z=])")
_VIEW_SAM = ("samtools", "view", "-bhS", "/dev/stdin")


def index_files(genome: Path) -> tuple[str, ...]:
    suffix = "ht2l" if genome.stat().st_size > 4 * 1024**3 - 200 else "ht2"
    return tuple(f"{genome.name}.hst.{index}.{suffix}" for index in range(1, 9))


def sample_bams(libraries: list[Library], related: Path | None) -> tuple[str, ...]:
    names = ["tissue0.bam.sorted.bam"] if related is not None else []
    for library in libraries:
        names.append(f"{library.prefix}.bam.sorted.bam")
        if library.mixed:
            names.append(f"{library.prefix}_lr.bam.sorted.bam")
    return tuple(names)


def sample_gtfs(bams: tuple[str, ...]) -> tuple[str, ...]:
    return tuple(f"{name}.gtf" for name in bams if "_lr." not in name)


def run(config: EvidenceInputs, tools: Tools, libraries: list[Library], related: Path | None) -> None:
    if related is not None:
        _related_transcripts(config, tools, related)
    for library in libraries:
        bam = Path(f"{library.prefix}.bam.sorted.bam")
        print(f"Assembling {library.prefix} ({library.kind})", flush=True)
        if library.short_reads:
            _short_alignments(config, tools, library, bam)
        elif library.kind == "isoseq":
            _long_alignments(config, tools, library.paths[0], bam, preset="splice:hq")
        else:
            _sort_bam(config, tools, library.paths[0], bam)

        gtfs = Path(f"{bam}.gtf")
        args = ["stringtie", "-p", config.threads, bam]
        if library.mixed:
            long_bam = Path(f"{library.prefix}_lr.bam.sorted.bam")
            if library.kind == "bam_mix":
                _sort_bam(config, tools, library.paths[1], long_bam)
            else:
                _long_alignments(config, tools, library.paths[2], long_bam, preset="splice")
            args.extend((long_bam, "--mix"))
        if library.kind in {"isoseq", "bam_isoseq"}:
            with tools.lines(*args, "-L") as assembly:
                write_lines(gtfs, _number_loci(assembly))
        else:
            with tools.lines(*args) as assembly:
                write_lines(gtfs, _number_loci(_expressed(assembly)))


def _short_alignments(config: EvidenceInputs, tools: Tools, library: Library, output: Path) -> None:
    short = library.paths[:2] if library.kind == "mix" else library.paths
    expected = {"fasta": b">", "fastq": b"@"}
    marker = first_base(short[0])
    valid = marker in {b">", b"@"} if library.kind == "mix" else marker == expected[library.kind]
    if not valid:
        raise ValueError(f"Unexpected {library.kind} read format: {short[0]}")
    command = ["hisat2", "-x", f"{config.genome}.hst"]
    if library.kind == "fasta":
        command.append("-f")
    command.extend(("-p", config.threads, "--min-intronlen", 20, "--max-intronlen", config.max_intron))
    if len(short) == 2:
        command.extend(("-1", short[0], "-2", short[1]))
    else:
        command.extend(("-U", short[0]))
    unsorted = Path(f"{library.prefix}.bam")
    # By default HISAT2 also uses splice sites found in earlier reads, so its alignments depend on the threads.
    command.extend(("--reorder", "--no-temp-splicesite"))
    tools.pipeline([command, _VIEW_SAM], unsorted)
    _sort_bam(config, tools, unsorted, output)


def _sort_bam(config: EvidenceInputs, tools: Tools, path: Path, output: Path) -> None:
    tools.run("samtools", "sort", "-@", config.threads, "-m", "1G", path, "-T", "sts", "-O", "bam", stdout=output)


def _expressed(lines: Iterator[str]) -> Iterator[str]:
    keep = False
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        feature = Feature.parse(line)
        if feature.kind == "transcript":
            fields = feature.attrs
            keep = float(fields.get("TPM", 0)) > 0 or float(fields.get("FPKM", 0)) > 0
        if keep:
            yield line.rstrip("\n")


def _number_loci(lines: Iterable[str], label: str = "STRG") -> Iterator[str]:
    """Order the loci of a StringTie assembly by position and number them again.

    With several threads StringTie numbers and prints its bundles in the order they finish.
    """
    loci = defaultdict(list)
    for line in lines:
        if line.startswith("#") or not line.strip():
            continue
        row = Feature.parse(line)
        loci[row.attrs["gene_id"]].append(row)

    def position(item: tuple[str, list[Feature]]) -> tuple:
        gene, rows = item
        content = [str(row).replace(f'"{gene}', '"') for row in rows]
        return rows[0].seqid, min(row.start for row in rows), max(row.end for row in rows), rows[0].strand, content

    for number, (gene, rows) in enumerate(sorted(loci.items(), key=position), 1):
        for row in rows:
            annotation = row.annotation.replace(f'"{gene}"', f'"{label}.{number}"')
            yield str(replace(row, annotation=annotation.replace(f'"{gene}.', f'"{label}.{number}.')))


def _minimap_sam(config: EvidenceInputs, tools: Tools, reads: Path, preset: str, output: Path) -> Path:
    if first_base(reads) not in {b">", b"@"}:
        raise ValueError(f"Expected a FASTA or FASTQ file: {reads}")
    with output.open("w") as sam:
        for name, length in fasta.sizes(config.genome):
            print(f"@SQ\tSN:{name}\tLN:{length}", file=sam)
        with tools.lines("minimap2", "-a", "-u", "f", "-x", preset, "-t", config.threads,
                         "-G", config.max_intron, config.genome, reads) as alignment:
            for line in alignment:
                if not line.startswith("@"):
                    sam.write(line)
    return output


def _long_alignments(config: EvidenceInputs, tools: Tools, reads: Path, output: Path, preset: str) -> None:
    sam = _minimap_sam(config, tools, reads, preset, output.with_suffix(".sam"))
    bam = output.with_suffix(".unsorted.bam")
    tools.run(*_VIEW_SAM, stdin=sam, stdout=bam)
    _sort_bam(config, tools, bam, output)


def _related_transcripts(config: EvidenceInputs, tools: Tools, reads: Path) -> None:
    native = _minimap_sam(config, tools, reads, "splice:hq", Path("tissue0.sam"))
    raw = Path("tissue0.bam")
    tools.run(*_VIEW_SAM, stdin=native, stdout=raw)
    header = Path("tissue0.header")
    body = Path("tissue0.body")
    with header.open("w") as h, body.open("w") as b, tools.lines("samtools", "view", "-h", raw) as rows:
        for line in rows:
            (h if line.startswith("@") else b).write(line)
    ranked = Path("tissue0.mapq.sorted.sam")
    tools.run("sort", "-S", "50%", "-nrk5,5", body, stdout=ranked, env=SORT_ENV)
    selected = Path("tissue0.filtered.sam")
    counts = Counter()
    with header.open() as headers, ranked.open() as rows, selected.open("w") as out:
        out.writelines(headers)
        for line in rows:
            name, _, _, _, mapq, _ = line.split("\t", 5)
            if counts[name] < 2 or int(mapq) > 0:
                counts[name] += 1
                out.write(line)
    bam = Path("tissue0.prepared.bam")
    tools.run(*_VIEW_SAM, stdin=selected, stdout=bam)
    sorted_bam = Path("tissue0.prepared.sorted.bam")
    _sort_bam(config, tools, bam, sorted_bam)
    annotations = _reference_junctions(reads)
    with tools.lines("samtools", "view", "-h", sorted_bam) as rows:
        repaired = write_lines(Path("tissue0.fixed.sam"), _repair_related(rows, annotations))
    output = Path("tissue0.bam.sorted.bam")
    tools.run(*_VIEW_SAM, stdin=repaired, stdout=output)
    with tools.lines("stringtie", "-g", 1, "-m", 100, "-t", "-j", 1, "-l", "REFSTRG", "-f", "0.01",
                     "-c", 1, "-p", config.threads, output) as assembly:
        write_lines(Path(f"{output}.gtf"), _number_loci(assembly, "REFSTRG"))


def _reference_junctions(fasta: Path) -> dict[str, set[int]]:
    junctions = {}
    with fasta.open() as stream:
        for line in stream:
            if line.startswith(">"):
                fields = line[1:].split()
                if len(fields) == 5:
                    junctions[fields[0]] = {int(exon.split("-", 1)[0]) for exon in fields[-1].split(",")[1:]}
    return junctions


def _repair_related(rows: Iterator[str], known: dict[str, set[int]]) -> Iterator[str]:
    for line in rows:
        if line.startswith("@"):
            yield line.rstrip("\n")
            continue
        name, flag, ref, pos, mapq, cigar, remaining = line.rstrip("\n").split("\t", 6)
        if name in known:
            parts = _CIGAR.findall(cigar)
            offset = 1
            forward = flag == "0"
            indices = range(len(parts)) if forward else range(len(parts) - 1, 0, -1)
            for index in indices:
                count, op = parts[index]
                if op == "N" and offset not in known[name]:
                    parts[index] = count, "D"
                consumed = {"M", "X", "D", "=", "N"} if forward else {"M", "S", "I"}
                if op in consumed:
                    offset += int(count)
            if parts:
                cigar = "".join(count + op for count, op in parts)
        for replicate in range(1, 7):
            yield "\t".join((f"{name}.{replicate}", flag, ref, pos, mapq, cigar, remaining))
