from collections import Counter, defaultdict
from collections.abc import Iterable
from dataclasses import replace
from pathlib import Path
from typing import TextIO

import numpy as np

from ..io.annotation import Feature, read_features
from ..io.reads import fasta_sequences
from ..model import ModelSource, split_name


_WINDOWS = {"Donor": 16, "Acceptor": 30}
_COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")
_ENCODE = bytes(4 if base not in b"ACGT" else b"ACGT".index(base) for base in range(256))
_SCORE_SCALE = np.array([1.0, 0.45, 0.32])


def _window(sequence: bytes, start: int, width: int, strand: str) -> bytes:
    if start < 0:
        start = max(0, len(sequence) + start)
    window = sequence[start:start + width].upper()
    return window if strand == "+" else window.translate(_COMPLEMENT)[::-1]


def _site_window(sequence: bytes, coordinate: int, width: int, strand: str, *, donor: bool) -> bytes:
    offset = 3 if (strand == "+") == donor else width - 3
    return _window(sequence, coordinate - offset, width, strand)


def _kmer_indices(windows: np.ndarray, order: int) -> np.ndarray:
    codes = np.lib.stride_tricks.sliding_window_view(windows, order, axis=1)
    indices = codes @ (4 ** np.arange(order - 1, -1, -1, dtype=np.int16))
    indices[(codes >= 4).any(axis=2)] = 4 ** order
    return indices


def _encoded(windows: list[bytes], width: int) -> np.ndarray:
    data = b"".join(window.ljust(width, b"N") for window in windows)
    return np.frombuffer(data.translate(_ENCODE), dtype=np.uint8).reshape(-1, width)


def _count_weights(windows: list[bytes], width: int, order: int) -> np.ndarray:
    encoded = _encoded(windows, width)
    codes = _kmer_indices(encoded, order)
    alphabet = 4 ** order
    positions = np.arange(codes.shape[1]) * (alphabet + 1)
    counts = np.bincount((codes + positions).ravel(), minlength=len(positions) * (alphabet + 1))
    counts = counts.reshape(-1, alphabet + 1)[:, :alphabet]
    return np.log(counts / (len(windows) + 1) * alphabet + 1e-10)


def train(genome: dict[str, bytes], sites: dict, output: TextIO, diagnostics: TextIO) -> None:
    sequences: dict[str, list[bytes]] = {name: [] for name in _WINDOWS}
    for (kind, seqid, coordinate, *fields), half in sites.items():
        if kind == "pair":
            continue
        strand = fields[0]
        name = "Donor" if kind == "don" else "Acceptor"
        window = _site_window(genome[seqid], coordinate, _WINDOWS[name], strand, donor=kind == "don")
        if b"N" in window:
            continue
        sequences[name].append(window)
        print(f"DEBUG {name.lower()} {window.decode()} {strand} {half:.15g} {seqid} {coordinate}",
              file=diagnostics)

    print("zoeHMM", file=output)
    for order in (1, 2, 3):
        for name, width in _WINDOWS.items():
            print(f"{name} {order - 1}HMM", file=output)
            for weights in _count_weights(sequences[name], width, order):
                print("".join(f"{weight:.3f} " for weight in weights), file=output)
            print("NN TRM", file=output)
    for name, width in _WINDOWS.items():
        start = 2 if name == "Donor" else width - 9
        print(f"S{name}", file=output)
        counts = Counter(window[start:start + 7] for window in sequences[name])
        for pattern, count in counts.most_common():
            weight = np.log(count / (len(sequences[name]) + 1) * 8192 + 1e-10)
            print(pattern.decode(), format(weight, ".15g"), file=output)
        print("NNNNNN", file=output)


def _weights(path: Path) -> tuple[dict[str, np.ndarray], dict[str, dict[bytes, float]]]:
    matrices = {}
    sparse = {}
    with path.open() as stream:
        for line in stream:
            title = line.strip()
            if title.endswith("HMM") and " " in title:
                table = []
                for row in stream:
                    if row.startswith("NN TRM"):
                        break
                    table.append([*map(float, row.split()), 0.0])
                matrices[title] = np.array(table)
            if title in {"SDonor", "SAcceptor"}:
                patterns = {}
                for row in stream:
                    if row.startswith("NNNNNN"):
                        break
                    pattern, score = row.split()
                    patterns[pattern.encode()] = float(score)
                sparse[title[1:]] = patterns
    return matrices, sparse


def _site_scores(matrices: dict[str, np.ndarray], name: str, windows: np.ndarray) -> np.ndarray:
    results = []
    previous = 0
    for order in (1, 2, 3):
        weights = matrices[f"{name} {order - 1}HMM"]
        codes = _kmer_indices(windows, order)
        values = weights[np.arange(codes.shape[1]), codes]
        # Accumulate in position order to retain the cutoff rounding of the reference.
        total = np.add.accumulate(values, axis=1)[:, -1]
        results.append(total + previous)
        previous = values[:, 0]
    return np.column_stack(results)


def _transcript_junctions(rows: Iterable[Feature]):
    transcript = None
    previous = None
    rank = 0
    for row in rows:
        if row.kind in {"transcript", "mRNA"}:
            transcript = row
            yield transcript, None, None, 0
            previous = None
            rank = 0
        elif row.kind == "exon" and transcript is not None:
            if previous is not None:
                rank += 1
                yield transcript, previous, row, rank
            previous = row


def _score_batch(batch: list, genome: dict[str, bytes], positive, negative, patterns, diagnostics: TextIO):
    donors, acceptors = [], []
    for _, left, right, _ in batch:
        if right.strand == "+":
            donor, acceptor = left.end, right.start - 1
        else:
            donor, acceptor = right.start - 1, left.end
        sequence = genome[right.seqid]
        donors.append(_site_window(sequence, donor, _WINDOWS["Donor"], right.strand, donor=True))
        acceptors.append(_site_window(sequence, acceptor, _WINDOWS["Acceptor"], right.strand, donor=False))
    encoded_donors = _encoded(donors, _WINDOWS["Donor"])
    encoded_acceptors = _encoded(acceptors, _WINDOWS["Acceptor"])
    donor = _site_scores(positive, "Donor", encoded_donors)
    acceptor = _site_scores(positive, "Acceptor", encoded_acceptors)
    if negative:
        donor_background = _site_scores(negative, "Donor", encoded_donors)
        acceptor_background = _site_scores(negative, "Acceptor", encoded_acceptors)
    else:
        donor_background = acceptor_background = np.zeros_like(donor)
    junctions = (donor - donor_background + acceptor - acceptor_background) * _SCORE_SCALE
    junctions += 2.3 if negative else -4
    for i, (transcript, left, right, rank) in enumerate(batch):
        attrs = transcript.attrs
        identity = attrs["ID"]
        strand = right.strand
        donor_coordinate, acceptor_coordinate = (left.end, right.start) if strand == "+" else (right.end, left.start)
        for name, coordinate, window, score in (
            ("donor", donor_coordinate, donors[i], donor[i, 2] - donor_background[i, 2]),
            ("acceptor", acceptor_coordinate, acceptors[i], acceptor[i, 2] - acceptor_background[i, 2]),
        ):
            print(identity, attrs.get("geneID", ""), name, rank, right.seqid, strand, coordinate,
                  window.decode(), format(score * 0.32 + 2.3, ".15g"), sep="\t", file=diagnostics)
        fixed = patterns["Donor"].get(donors[i][2:9], -10000) + patterns["Acceptor"].get(acceptors[i][-9:-2], -10000)
        yield identity, (fixed, *junctions[i], donor[i, 2], acceptor[i, 2])


def score(source: Path, genome: dict[str, bytes], coding: Path, background: Path,
          output: TextIO, diagnostics: TextIO) -> None:
    print("DEBUG Loading genome sequence", "DEBUG Loading SNAP HMMs", sep="\n", file=output)
    positive, patterns = _weights(coding)
    negative = {}
    if background.exists() and background.stat().st_size:
        print("DEBUG Loading NEG HMMs", file=output)
        negative, _ = _weights(background)
    minima = {}
    batch = []

    def flush():
        for identity, values in _score_batch(batch, genome, positive, negative, patterns, diagnostics):
            minima[identity] = tuple(map(min, minima[identity], values))
        batch.clear()

    for transcript, left, right, rank in _transcript_junctions(read_features(source)):
        if left is None:
            minima[transcript.attrs["ID"]] = (10000,) * 6
        else:
            batch.append((transcript, left, right, rank))
            if len(batch) == 16384:
                flush()
    if batch:
        flush()
    for identity, values in minima.items():
        print(identity, *(f"{value:.15g}" for value in values), file=output)


def score_column(count: int) -> int:
    return 2 + int(count >= 1024) + int(count >= 4096)


def filter_transcripts(rows: Iterable[Feature], introns: int, scores_path: Path,
                       reliable_path: Path, cutoff: TextIO):
    column = score_column(introns)
    scores = {}
    with scores_path.open() as stream:
        for line in stream:
            values = line.split()
            if len(values) > column and values[0] != "DEBUG":
                scores[values[0]] = float(values[column])
    with reliable_path.open() as stream:
        exact = {line.split()[0] for line in stream if line.split()[-1] == "="}
    # Whatever a transcript was cut from, it counts as assembled from here on. Upstream does this only for multi-exon
    # ones, so a single-exon model split off a readthrough transcript keeps EviAnn and never gets a CDS.
    records = [(replace(row, source=ModelSource.ASSEMBLED), row.attrs) for row in rows]
    matched = sorted((scores[a["ID"]] for _, a in records if a["ID"] in exact and a["ID"] in scores), reverse=True)
    threshold = matched[int((len(matched) - 1) * 0.999)] if matched else 0.0
    print(f"{threshold:.15g}" if matched else "", file=cutoff)
    grouped = defaultdict(list)
    seen = set()
    for row, attrs in records:
        identity = attrs["ID"]
        name, sample_count, _ = split_name(identity)
        samples = int(sample_count or 0)
        value = 30 if name.startswith("REFSTRG") else scores.get(identity, 30)
        value += (samples if samples > 1 else 0) + (30 if identity in exact else 0)
        if value <= threshold:
            continue
        boundaries = attrs["exons"].split("-")
        if len(boundaries) > 2:
            # upstream groups by the intron chain alone, so chains on different contigs or strands share ends
            grouped[row.seqid, row.strand, tuple(boundaries[1:-1])].append(
                (row, attrs, int(boundaries[0]), int(boundaries[-1])))
        elif (key := (row.seqid, row.strand, attrs["exons"])) not in seen:
            seen.add(key)
            yield row
    # Transcripts with the same intron chain become one, with the mean of their ends.
    for (_, _, introns), copies in grouped.items():
        first, attrs, _, _ = copies[0]
        start = sum(copy[2] for copy in copies) // len(copies)
        end = sum(copy[3] for copy in copies) // len(copies)
        exons = "-".join((str(start), *introns, str(end)))
        yield replace(first, kind="transcript", start=start, end=end, score=".", phase=".").with_gff_attributes(
            ID=attrs["ID"], exonCount=str(len(",".join(introns).split(","))), exons=exons, geneID=attrs["geneID"],
        )


def masked_fasta(genome: Path, regions: Path) -> bytes:
    sequences = fasta_sequences(genome)
    masks = {name: bytearray(b"N" * len(sequence)) for name, sequence in sequences.items()}
    for row in read_features(regions):
        if row.kind == "locus":
            sequence = sequences[row.seqid]
            start, end = max(0, row.start - 2001), min(len(sequence), row.end + 2000)
            masks[row.seqid][start:end] = sequence[start:end]
    output = bytearray()
    for name, sequence in masks.items():
        output.extend(b">" + name.encode() + b"\n")
        output.extend(sequence)
        output.extend(b"\n")
    return bytes(output)
