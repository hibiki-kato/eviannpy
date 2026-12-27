from dataclasses import dataclass, replace
from pathlib import Path
import shutil

from ..driver import nonempty
from ..integrate.candidates import apply_candidates
from ..integrate.combine import Annotation
from ..integrate.protein_only import filter_proteins
from ..io.annotation import features, read_features, write_lines
from ..io.reads import fasta_sequences
from ..model import EXTERNAL_SUFFIX, is_external
from ..tools import Tools
from . import readthrough, splice_models
from .annotation_filters import filter_by_abundance, filter_by_class
from .common import EvidenceMode, Inputs, combine_pass, compare, final_combine, gffread, ids, names_table, write_bytes, write_ids
from .orfs import repair_broken_cds, transcript_only_cds
from .splice_filter import SpliceModels, prepare_transcripts, splice_filter, train_splice_models


@dataclass(frozen=True)
class CdsEvidence:
    """The CDS sources of the final pass. ``_add_external_cds`` returns a new one and leaves its input as it was."""

    alignments: Path  # protein alignments, or the external CDSs when no proteins were given
    protein_only: Path  # alignments no transcript matched, used as models of their own
    transcript_cds: Path  # TransDecoder CDSs on transcripts without a protein match
    proteins: Path  # FASTA behind the alignments

    def with_transcript_cds(self, alignments: Path) -> list[Path]:
        return [alignments, self.transcript_cds] if nonempty(self.transcript_cds) else [alignments]


def run(config: Inputs, tools: Tools) -> None:
    """The merge stage, flowchart boxes O1 through F13 (see docs/decision_map.md).

    Three combine passes each place CDSs on transcripts. The first supplies training introns, the second decides
    which proteins and transcripts are still unmatched, and the final one writes the annotation.
    """
    f = config.file
    if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY:
        alignments = _external_alignments(config, tools, Path("cds-alignments.gff"))
        proteins = config.cds_proteins
        tools.run("gffread", "-y", proteins, "-g", config.genome, config.external)
    else:
        alignments = write_bytes(Path("cds-alignments.gff"), gffread(tools, "-F", config.protein_alignment))
        proteins = config.proteins

    # First pass: every assembled transcript.
    prepared = prepare_transcripts(config, tools, alignments)
    first_matches = _class_filter(tools, alignments, prepared.matches, Path("first-pass.annotated.gff"))
    first = combine_pass(config, "first-pass", alignments, first_matches)
    genome = fasta_sequences(config.genome)
    models = train_splice_models(config, tools, genome, first.coding, prepared.transcripts)
    spliced = splice_filter(config, tools, genome, alignments, prepared, first.coding, models)

    # Second pass: transcripts with credible splice sites and enough abundance.
    splice_matches = compare(tools, alignments, spliced.transcripts, Path("splice-filtered"))
    abundant_ids = write_lines(f("transcripts_to_keep.txt"),
                               filter_by_abundance(filter_by_class(splice_matches, alignments), first.coding))
    keep = set(abundant_ids.read_text().split())
    abundant_matches = write_lines(
        f("protref.spliceFiltered.annotated.gtf"),
        (row for row in read_features(splice_matches) if row.attrs.get("transcript_id") in keep),
    )
    second_matches = write_bytes(Path("second-pass.annotated.gff"), gffread(tools, "-F", abundant_matches))
    second = combine_pass(config, "second-pass", alignments, second_matches, models.coding)

    # CDS evidence for the final pass.
    transcripts = _remove_readthroughs(config, tools, second.coding, spliced.transcripts, abundant_ids)
    protein_only = _protein_only_models(config, tools, genome, second, models, spliced.threshold)
    transcript_cds = transcript_only_cds(config, tools, second.noncoding)
    junction_proteins = _junction_proteins(config, tools, abundant_matches, alignments, protein_only)
    native = evidence = CdsEvidence(alignments, protein_only, transcript_cds, proteins)
    if config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS:
        evidence = _add_external_cds(config, tools, native, second.coding, transcripts)

    # Final pass.
    combine_inputs = [transcripts, junction_proteins]
    if nonempty(evidence.protein_only):
        combine_inputs = [evidence.protein_only, junction_proteins, transcripts]
    all_transcripts = write_bytes(f("all.combined.gtf"), gffread(tools, "-T", *combine_inputs))
    all_alignments = write_bytes(f("palign.all.gff"),
                                 gffread(tools, *evidence.with_transcript_cds(evidence.alignments)))
    all_hits = compare(tools, all_alignments, all_transcripts, f("protref.all"))
    formatted = _class_filter(tools, all_alignments, all_hits, f("protref.all.annotated.class.gff"))
    candidate_alignments, pools, consumed = all_alignments, {}, {}
    if config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS:
        candidate_alignments, formatted, pools, consumed = _select_with_external_cds(
            config, tools, native, evidence, all_transcripts, all_hits)
    repaired_cds = repair_broken_cds(config, tools, candidate_alignments, formatted, evidence.proteins,
                                     transcript_cds=native.transcript_cds)
    final_combine(config, tools, transcripts=all_transcripts, alignments=candidate_alignments, annotation=formatted,
                  proteins=evidence.proteins, coding_model=models.coding, repaired_cds=repaired_cds,
                  pools=pools, consumed=consumed)
    _publish(config, evidence)


def _publish(config: Inputs, evidence: CdsEvidence) -> None:
    """Give the final CDS evidence the file names upstream uses."""
    shutil.copyfile(evidence.alignments, config.file("palign.fixed.gff"))
    shutil.copyfile(evidence.protein_only, config.file("best_unused_proteins.gff"))
    shutil.copyfile(evidence.transcript_cds, config.file("u.cds.gff"))


def _select_with_external_cds(config: Inputs, tools: Tools, native: CdsEvidence, evidence: CdsEvidence,
                              transcripts: Path, all_hits: Path):
    """C2/F0 with external CDSs: choose each transcript's CDS with ``integrate.candidates.select``.

    Needs the gffcompare best match with externals (``all_hits``), the best match without them (from ``native``),
    and every candidate trmap finds. Returns the candidate alignments, the class-filtered selected matches, the
    candidate pools and the proteins consumed by transcripts that keep an external CDS.
    """
    f = config.file
    protein_reference = write_bytes(Path("protein-reference.gff"),
                                    gffread(tools, *native.with_transcript_cds(native.alignments)))
    protein_hits = compare(tools, protein_reference, transcripts, Path("protein-reference"))
    candidate_alignments = write_bytes(Path("candidate-alignments.gff"),
                                       gffread(tools, *native.with_transcript_cds(evidence.alignments)))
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
    """CF: keep matches whose class and extent are plausible."""
    matched = write_lines(output.with_suffix(".matched.gtf"), filter_by_class(annotation, palign))
    return write_bytes(output, gffread(tools, "-F", stdin=matched))


def _remove_readthroughs(config: Inputs, tools: Tools, coding: Path, transcripts: Path, keep_ids: Path) -> Path:
    """RD: from ``transcripts``, keep ``keep_ids`` without those whose coding model spans several loci."""
    f = config.file

    def evidence_ids():
        tid = ""
        for row in read_features(coding):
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
    readthroughs = write_lines(f("readthroughs.txt"), readthrough.detect_models(clustered.decode().splitlines()))
    retained = gffread(tools, "--ids", keep_ids, transcripts)
    return write_bytes(f("abundanceFiltered.spliceFiltered.gtf"),
                       gffread(tools, "-T", "--nids", readthroughs, stdin=retained))


def _protein_only_models(config: Inputs, tools: Tools, genome: dict[str, bytes], second: Annotation,
                         models: SpliceModels, threshold: float) -> Path:
    """UP, BUP: from the proteins the second pass left unused, keep the credible ones as models of their own."""
    f = config.file
    unused = second.unused_proteins
    best = Path("protein-only.gff")
    if not nonempty(unused):
        best.touch()
        return best
    for_scoring = write_lines(Path("unused-transcripts.gff"),
                              (replace(row, kind="transcript") if row.kind == "gene" else row
                               for row in read_features(unused)))
    scores = f("protein_splice_scores.txt")
    with scores.open("w") as output, f("protein_splice_scores.err").open("w") as diagnostics:
        splice_models.score(for_scoring, genome, models.coding, models.background, output, diagnostics)
    column = splice_models.score_column(models.introns)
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
    readthroughs = write_lines(f("readthrough_proteins.txt"), readthrough.detect_models(clustered.decode().splitlines()))
    groups = {}
    for row in features(gffread(tools, "-V", "--tlf", "-g", config.genome, filtered).decode().splitlines()):
        a = row.attrs
        if "CDSphase" in a:
            groups.setdefault((a["exons"], row.seqid, row.strand), []).append(a["ID"])
    copies = {group[0]: len(group) for group in groups.values()}
    remaining = gffread(tools, "--nids", readthroughs, "--cluster-only", "--tlf",
                        "-g", config.genome, "-V", filtered)
    clustered_rows = features(remaining.decode().splitlines())
    mito = set(config.mito.read_text().splitlines())
    write_lines(best, filter_proteins(genome, filtered, copies, second.coding, mito, clustered_rows))
    return best


def _junction_proteins(config: Inputs, tools: Tools, annotated: Path, palign: Path, unused: Path) -> Path:
    """JP: proteins that share only some introns with a transcript (class j) also enter as transcripts."""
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


def _add_external_cds(config: Inputs, tools: Tools, native: CdsEvidence, coding: Path,
                      transcripts: Path) -> CdsEvidence:
    """XC: add the external CDSs that match a locus or lie outside every locus, and drop the transcript CDSs that
    they replace."""
    external = _external_alignments(config, tools, config.file("palign.ext.gff"))
    external_proteins = gffread(tools, "-y", "/dev/stdout", "-g", config.genome, config.external)
    proteins = write_bytes(Path(f"{config.proteins.name}.all"),
                           external_proteins + config.unique_proteins.read_bytes())
    annotated = write_bytes(Path("annotated-and-unused.gff"), coding.read_bytes() + native.protein_only.read_bytes())
    match_k = compare(tools, annotated, external, Path("externalk"))
    match_t = compare(tools, transcripts, external, Path("externalt"))
    in_loci = ids(match_k, "transcript_id", "c", "=") | ids(match_t, "transcript_id", "c", "=")
    outside_loci = ids(match_k, "transcript_id", "u", "p", "o", "x", "s") - in_loci

    accepted = write_ids(Path("external-keep.txt"), in_loci | outside_loci)
    alignments = write_bytes(
        Path("cds-alignments.with-external.gff"),
        native.alignments.read_bytes() + gffread(tools, "-F", "--keep-exon-attrs", "--ids", accepted, external),
    )
    protein_only = native.protein_only
    if outside_loci:
        ids_file = write_ids(Path("external.noloci"), outside_loci)
        rows = features(gffread(tools, "-F", "--keep-exon-attrs", "--ids", ids_file, external).decode().splitlines())
        extra = write_lines(Path("external-only.gff"),
                            (replace(row, kind="transcript") if row.kind == "gene" else row for row in rows))
        protein_only = write_bytes(Path("protein-only.with-external.gff"),
                                   native.protein_only.read_bytes() + extra.read_bytes())
    transcript_cds = native.transcript_cds
    if nonempty(transcript_cds):
        overlapping = compare(tools, external, transcript_cds, Path("externalu"))
        excluded = write_ids(Path("external-u-exclude.txt"), ids(overlapping, "transcript_id", "=", "k", "c", "j"))
        transcript_cds = write_bytes(Path("transcript-cds.with-external.gff"),
                                     gffread(tools, "-F", "--keep-exon-attrs", "--nids", excluded, transcript_cds))
    return CdsEvidence(alignments, protein_only, transcript_cds, proteins)
