from dataclasses import replace
from pathlib import Path

from ..driver import nonempty
from ..integrate.candidates import apply_candidates
from ..integrate.protein_only import filter_proteins
from ..io.annotation import features, read_features, write_lines
from ..io.reads import fasta_sequences
from ..model import EXTERNAL_SUFFIX, is_external
from ..tools import Tools
from . import readthrough, splice_models
from .annotation_filters import filter_by_abundance, filter_by_class
from .common import EvidenceMode, Inputs, combine, compare, final_combine, gffread, ids, names_table, write_bytes, write_ids
from .orfs import repair_broken_cds, transcript_only_cds
from .splice_filter import first_pass_references, prepare_transcripts, splice_filter, train_splice_models


def run(config: Inputs, tools: Tools) -> None:
    """The merge stage, flowchart boxes O1 through F13 (see docs/decision_map.md)."""
    f = config.file
    palign = f("palign.fixed.gff")
    if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY:
        _external_alignments(config, tools, palign)
        proteins = config.cds_proteins
        tools.run("gffread", "-y", proteins, "-g", config.genome, config.external)
    else:
        write_bytes(palign, gffread(tools, "-F", config.protein_alignment))
        proteins = config.proteins
    empty = Path("empty")
    empty.touch()

    annotated = prepare_transcripts(config, tools, palign)
    filtered = _class_filter(tools, palign, annotated, Path("first-pass.annotated.gff"))
    combine(config, palign, filtered, empty, empty)
    first_pass_references(config, tools)
    genome = fasta_sequences(config.genome)
    train_splice_models(config, tools, genome)
    splice_filtered = splice_filter(config, tools, annotated, palign, genome)
    splice_hits = compare(tools, palign, splice_filtered, f("protref.spliceFiltered"))
    matches = filter_by_class(splice_hits, palign)
    keep_file = write_lines(f("transcripts_to_keep.txt"), filter_by_abundance(matches, f("k.gff")))
    keep = set(keep_file.read_text().split())
    restricted = write_lines(
        Path("abundance-hits.gtf"), (row for row in read_features(splice_hits) if row.attrs.get("transcript_id") in keep),
    )
    restricted.replace(splice_hits)
    second_input = write_bytes(Path("second-pass.annotated.gff"), gffread(tools, "-F", splice_hits))
    combine(config, palign, second_input, f("coding.pwm"), empty)

    abundance_filtered = _remove_readthroughs(config, tools, splice_filtered)
    best_unused = _unused_proteins(config, tools, genome)
    u_cds = transcript_only_cds(config, tools)
    proteins_j = _junction_proteins(config, tools, splice_hits, palign, best_unused)
    nonexternal = write_bytes(Path("without-external.gff"), palign.read_bytes())
    native_cds = []
    if config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS:
        if nonempty(u_cds):
            native_cds.append(write_bytes(Path("transcript-candidates.gff"), u_cds.read_bytes()))
        proteins = _merge_external(config, tools, palign, best_unused, abundance_filtered, u_cds)

    combine_inputs = [abundance_filtered, proteins_j]
    if nonempty(best_unused):
        combine_inputs = [best_unused, proteins_j, abundance_filtered]
    all_transcripts = write_bytes(f("all.combined.gtf"), gffread(tools, "-T", *combine_inputs))
    all_cds = [u_cds] if nonempty(u_cds) else []
    all_palign = write_bytes(f("palign.all.gff"), gffread(tools, palign, *all_cds))
    all_hits = compare(tools, all_palign, all_transcripts, f("protref.all"))
    formatted = _class_filter(tools, all_palign, all_hits, f("protref.all.annotated.class.gff"))
    candidate_alignments, pools, consumed = all_palign, {}, {}
    if config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS:
        candidate_alignments, formatted, pools, consumed = _select_with_external_cds(
            config, tools, palign, nonexternal, native_cds, all_transcripts, all_hits)

    repair_broken_cds(config, tools, candidate_alignments, formatted, proteins,
                      transcript_cds=native_cds[0] if native_cds else u_cds)
    final_combine(config, tools, candidate_alignments, formatted, proteins, pools, consumed)


def _select_with_external_cds(config: Inputs, tools: Tools, palign: Path, nonexternal: Path, native_cds: list[Path],
                              transcripts: Path, all_hits: Path):
    """C2/F0 with external CDSs: choose each transcript's CDS with ``integrate.candidates.select``.

    Needs the gffcompare best match with externals (``all_hits``), the best match without them, and every
    candidate trmap finds. Returns the candidate alignments, the class-filtered selected matches, the candidate
    pools and the proteins consumed by transcripts that keep an external CDS.
    """
    f = config.file
    protein_reference = write_bytes(Path("protein-reference.gff"), gffread(tools, nonexternal, *native_cds))
    protein_hits = compare(tools, protein_reference, transcripts, Path("protein-reference"))
    candidate_alignments = write_bytes(Path("candidate-alignments.gff"), gffread(tools, palign, *native_cds))
    matches = Path("cds-candidates.trmap")
    tools.run("trmap", candidate_alignments, transcripts, stdout=matches)
    names = dict(
        line.split() for line in names_table(transcripts, Path("candidate-names.txt")).read_text().splitlines()
    )
    selected = f("protref.all.selected.gtf")
    pools, consumed = apply_candidates(all_hits, protein_hits, matches, names, selected)
    formatted = _class_filter(tools, candidate_alignments, selected, f("protref.all.selected.class.gff"))
    return candidate_alignments, formatted, pools, consumed


def _class_filter(tools: Tools, palign: Path, annotation: Path, output: Path) -> Path:
    matched = write_lines(Path("class-filtered.gtf"), filter_by_class(annotation, palign))
    return write_bytes(output, gffread(tools, "-F", stdin=matched))


def _remove_readthroughs(config: Inputs, tools: Tools, splice_filtered: Path) -> Path:
    f = config.file

    def evidence_ids():
        tid = ""
        for row in read_features(f("k.gff")):
            if row.kind == "gene":
                continue
            a = row.attrs
            if "evidence_transcript_id" in a:
                tid = a["evidence_transcript_id"]
                yield row.with_gff_attributes(ID=tid)
            else:
                yield row.with_gff_attributes(Parent=tid)

    renamed = write_lines(Path("evidence-transcripts.gff"), evidence_ids())
    clustered = gffread(tools, "--cluster-only", stdin=renamed)
    write_lines(f("readthroughs.txt"), readthrough.detect_models(clustered.decode().splitlines()))
    retained = gffread(tools, "--ids", f("transcripts_to_keep.txt"), splice_filtered)
    return write_bytes(f("abundanceFiltered.spliceFiltered.gtf"),
                       gffread(tools, "-T", "--nids", f("readthroughs.txt"), stdin=retained))


def _unused_proteins(config: Inputs, tools: Tools, genome: dict[str, bytes]) -> Path:
    f = config.file
    unused = f("unused_proteins.gff")
    best = f("best_unused_proteins.gff")
    if not nonempty(unused):
        best.touch()
        return best
    for_scoring = write_lines(Path("unused-transcripts.gff"),
                              (replace(row, kind="transcript") if row.kind == "gene" else row
                               for row in read_features(unused)))
    scores = f("protein_splice_scores.txt")
    with scores.open("w") as output, f("protein_splice_scores.err").open("w") as diagnostics:
        splice_models.score(for_scoring, genome, f("coding.pwm"), f("neg.pwm"), output, diagnostics)
    introns = int(f("num_introns.txt").read_text())
    column = splice_models.score_column(introns)
    threshold = float(f("WAM_THRESHOLD.txt").read_text().strip() or 0)
    scores_by_id = {}
    for line in scores.read_text().splitlines():
        cols = line.split()
        if len(cols) > column and cols[0] != "DEBUG":
            scores_by_id[cols[0]] = float(cols[column]), float(cols[1])

    def passing_rows():
        keep = False
        for row in read_features(unused):
            if row.kind == "gene":
                tid = row.attrs["ID"]
                score, exonic = scores_by_id.get(tid, (0, 0))
                keep = is_external(tid) or (score > threshold and exonic > threshold)
            if keep:
                yield row

    filtered = write_lines(f("unused_proteins.spliceFiltered.gff"), passing_rows())
    clustered = gffread(tools, "--cluster-only", filtered, "-g", config.genome, "-V")
    write_lines(f("readthrough_proteins.txt"), readthrough.detect_models(clustered.decode().splitlines()))
    groups = {}
    for row in features(gffread(tools, "-V", "--tlf", "-g", config.genome, filtered).decode().splitlines()):
        a = row.attrs
        if "CDSphase" in a:
            groups.setdefault((a["exons"], row.seqid, row.strand), []).append(a["ID"])
    copies = {group[0]: len(group) for group in groups.values()}
    remaining = gffread(tools, "--nids", f("readthrough_proteins.txt"), "--cluster-only", "--tlf",
                        "-g", config.genome, "-V", filtered)
    clustered_rows = features(remaining.decode().splitlines())
    mito = set(config.mito.read_text().splitlines())
    write_lines(best, filter_proteins(genome, filtered, copies, f("k.gff"), mito, clustered_rows))
    return best


def _junction_proteins(config: Inputs, tools: Tools, annotated: Path, palign: Path, unused: Path) -> Path:
    junction_ids = write_ids(Path("junction-protein-ids.txt"), ids(annotated, "cmp_ref", "j"))
    unused_ids = write_ids(Path("best-unused-ids.txt"), {
        a["ID"] for row in read_features(unused) if "geneID" in (a := row.attrs) and "ID" in a
    })
    junctions = gffread(tools, "-T", "--ids", junction_ids, palign)
    rows = features(gffread(tools, "-T", "--nids", unused_ids, stdin=junctions).decode().splitlines())
    return write_lines(config.file("j_proteins.gtf"), (replace(row, source="EviAnnP") for row in rows))


def _external_alignments(config: Inputs, tools: Tools, output: Path) -> Path:
    tagged = config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS
    def cds_as_exons():
        for row in read_features(config.external):
            if row.kind == "CDS":
                if not tagged and row.strand not in {"+", "-"}:
                    row = replace(row, strand="+")
                yield row
                yield replace(row, kind="exon")

    rows = write_lines(Path("external-cds-exons.gff"), cds_as_exons())
    options = ("-J", "-g", config.genome) if tagged else ()
    clean = gffread(tools, "-F", *options, stdin=rows)
    suffix = EXTERNAL_SUFFIX if tagged else ""

    def external_ids():
        parents = {}
        for row in features(clean.decode().splitlines()):
            a = row.attrs
            if row.kind in {"transcript", "mRNA"}:
                parents[a["ID"]] = f"{a['ID']}:{row.seqid}:{(row.start + row.end) / 2:.15g}{suffix}"
            elif row.kind.upper() == "CDS":
                renamed = row.with_gff_attributes(Parent=parents[a["Parent"]])
                yield replace(renamed, kind="CDS")
                yield replace(renamed, kind="exon")

    renamed = write_lines(Path("external-renamed.gff"), external_ids())

    def external_alignment():
        for row in features(gffread(tools, "-F", stdin=renamed).decode().splitlines()):
            if row.kind == "transcript":
                row = row.with_gff_attributes(ID=row.attrs["ID"], geneID=row.attrs["ID"],
                                              identity="100.00", similarity="100.00")
                row = replace(row, kind="gene")
            yield replace(row, source="EviAnnE") if tagged else row
    return write_lines(output, external_alignment())


def _merge_external(config: Inputs, tools: Tools, palign: Path, unused: Path, transcripts: Path, u_cds: Path) -> Path:
    f = config.file
    external = _external_alignments(config, tools, f("palign.ext.gff"))
    external_proteins = gffread(tools, "-y", "/dev/stdout", "-g", config.genome, config.external)
    merged_proteins = write_bytes(Path(f"{config.proteins.name}.all"), external_proteins + config.unique_proteins.read_bytes())
    coding = write_bytes(Path("annotated-and-unused.gff"), f("k.gff").read_bytes() + unused.read_bytes())
    match_k = compare(tools, coding, external, Path("externalk"))
    match_t = compare(tools, transcripts, external, Path("externalt"))
    in_loci = ids(match_k, "transcript_id", "c", "=") | ids(match_t, "transcript_id", "c", "=")
    outside_loci = ids(match_k, "transcript_id", "u", "p", "o", "x", "s") - in_loci
    accepted = write_ids(Path("external-keep.txt"), in_loci | outside_loci)
    with palign.open("ab") as stream:
        stream.write(gffread(tools, "-F", "--keep-exon-attrs", "--ids", accepted, external))
    if outside_loci:
        ids_file = write_ids(Path("external.noloci"), outside_loci)
        extra_rows = features(gffread(tools, "-F", "--keep-exon-attrs", "--ids", ids_file, external).decode().splitlines())
        with unused.open("a") as stream:
            for row in extra_rows:
                print(replace(row, kind="transcript") if row.kind == "gene" else row, file=stream)
    if nonempty(u_cds):
        overlapping = compare(tools, external, u_cds, Path("externalu"))
        excluded = write_ids(Path("external-u-exclude.txt"), ids(overlapping, "transcript_id", "=", "k", "c", "j"))
        new_cds = gffread(tools, "-F", "--keep-exon-attrs", "--nids", excluded, u_cds)
        u_cds.write_bytes(new_cds)
    return merged_proteins
