"""The stages of a run, in order, and the files each one reads and publishes.

``annotate`` checks the tools and works out what evidence there is. Then the stages run: the evidence stages
(``stages.evidence``, skipped with a checkpoint), ``_merge``, ``_ab_initio`` and ``_finalize``. A stage names the files it
reads, and ``Workspace`` knows where each was last published.
"""

import argparse
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field
from functools import partial
import json
import math
from pathlib import Path
import sys

from .driver import Driver, Stage, nonempty
from .heuristics import SNAP_MAX_DERIVED_INTRON
from .io import fasta
from .io.reads import load_manifest
from .stages import ab_initio, evidence, finalize, merge
from .stages.common import EvidenceInputs, EvidenceMode, Inputs
from .tools import Tools


TOOLS = frozenset({"gffread", "gffcompare", "blastp", "makeblastdb", "TransDecoder.LongOrfs", "TransDecoder.Predict",
                   "trmap"})
SNAP_TOOLS = frozenset({"snap", "fathom", "forge", "gff3_to_zff.pl", "hmm-assembler.pl"})

# Published files, named by what follows the genome's file name. The debug files are published only with --debug.
MODELS = ("k.gff", "u.gff")  # coding and noncoding models; ab_initio replaces those of merge
MERGE_EVIDENCE = ("palign.fixed.gff", "palign.all.gff", "spliceFiltered.gtf", "all.combined.gtf",
                  "protref.all.annotated.class.gff", "coding.pwm", "fixed_cds.txt")
MERGE_DEBUG = ("gtf", "protref.annotated.gtf", "num_introns.txt", "neg.pwm", "transcript_splice_scores.txt",
               "WAM_THRESHOLD.txt", "protref.spliceFiltered.annotated.gtf", "abundanceFiltered.spliceFiltered.gtf",
               "best_unused_proteins.gff", "u.cds.gff", "j_proteins.gtf", "protref.all.annotated.gtf",
               "broken_ref.faa", "good_cds.fa", "broken_cds.fa", "broken_cds.blastp")
MERGE_EXTERNAL_DEBUG = ("protref.all.selected.gtf", "protref.all.selected.class.gff")
AB_INITIO_DEBUG = ("snap.combined.gtf", "snap.filtered.gff", "spliceFiltered.nomatch.gtf")
LOCI_DEBUG = ("k.std.gff", "locus_transcripts")


@dataclass
class Workspace:
    """Runs stages and remembers where each file is, so that a later stage asks for it by name."""

    driver: Driver
    config: Inputs
    files: dict[str, Path] = field(default_factory=dict)

    def names(self, *suffixes: str) -> tuple[str, ...]:
        return tuple(self.config.file(suffix).name for suffix in suffixes)

    def run(self, name: str, action: Callable[[], None], reads: Iterable[str], writes: Iterable[str], *,
            required: Iterable[str] = (), stored_as: dict[str, str] | None = None) -> None:
        """``required`` outputs must not be empty. ``stored_as`` gives an output another path in the run directory."""
        outputs = {output: output for output in writes} | (stored_as or {})
        self.driver.run(Stage(name, action, {read: self.files[read] for read in reads}, outputs, frozenset(required)))
        self.files.update((output, self.driver.root / path) for output, path in outputs.items())


def _max_intron(genome: Path, requested: int, ploidy: int) -> int:
    if requested > 1:
        return requested
    size = fasta.total_length(genome)
    return max(100_000, int(math.sqrt(size / 1000 / (ploidy if ploidy > 0 else 2) * 2) * 1000))


def _genome_allows_snap(requested_intron: int, max_intron: int) -> bool:
    """DAB: only an intron limit derived from the genome size switches SNAP off; one set with -m never does."""
    return requested_intron > 1 or max_intron <= SNAP_MAX_DERIVED_INTRON


def _evidence_mode(external: Path | None, genome: Path, proteins: Path | None,
                   checkpoint: dict[str, Path] | None) -> EvidenceMode | None:
    """None when it depends on protein alignments that do not exist yet."""
    if external is None:
        return EvidenceMode.PROTEIN_ONLY
    if proteins is None:
        return EvidenceMode.EXTERNAL_CDS_ONLY
    if checkpoint is None:
        return None
    alignment = checkpoint.get(f"{genome.name}.{proteins.name}.uniq.palign.gff")
    if alignment is not None and nonempty(alignment):
        return EvidenceMode.PROTEIN_AND_EXTERNAL_CDS
    return EvidenceMode.EXTERNAL_CDS_ONLY


def annotate(args: argparse.Namespace, genome: Path, proteins: Path | None,
             checkpoint: dict[str, Path] | None, tools: Tools) -> None:
    root = args.workdir
    scratch = root / ".eviannpy"
    scratch.mkdir(exist_ok=True)
    tools.env.setdefault("PERL_HASH_SEED", "0")
    tools.env.setdefault("PERL_PERTURB_KEYS", "0")
    tools.env["TMPDIR"] = str(scratch)

    # Check the tools before any work. Whether SNAP runs may be known only after the proteins are aligned.
    manifest = args.rnaseq.resolve() if args.rnaseq else None
    related = args.est.resolve() if args.est else None
    libraries = load_manifest(manifest) if manifest and checkpoint is None else []
    max_intron = _max_intron(genome, args.max_intron, args.ploidy)
    snap_allowed = _genome_allows_snap(args.max_intron, max_intron)
    if not snap_allowed:
        print(f"Genome too big (maximum intron {max_intron}): skipping ab initio gene finding", flush=True)
    mode = _evidence_mode(args.cds, genome, proteins, checkpoint)
    needed = set(TOOLS)
    if checkpoint is None:
        needed |= evidence.required_tools(libraries, related)
    if mode is not None and mode.runs_snap and snap_allowed:
        needed |= SNAP_TOOLS
    versions = tools.preflight(needed)
    options = {
        "threads": args.threads, "max_intron": max_intron,
        "min_prot": args.min_prot, "lnc_min_tpm": args.lncrnamintpm,
        "partial": args.partial, "tools": versions,
        "perl_hash_seed": tools.env["PERL_HASH_SEED"],
        "perl_perturb_keys": tools.env["PERL_PERTURB_KEYS"],
    }
    with tools.log.open("a") as log:
        print(json.dumps({"argv": sys.argv, "options": options, "checkpoint": str(args.checkpoint)}), file=log)

    driver = Driver(root, options)
    evidence_args = (Path(genome.name), Path(proteins.name) if proteins else None, args.threads, max_intron)
    if checkpoint is None:
        checkpoint = evidence.prepare(driver, EvidenceInputs(*evidence_args), tools, genome, proteins,
                                      libraries, manifest, related)
    if mode is None:
        # Fresh protein alignments can be empty even when both inputs were supplied.
        mode = _evidence_mode(args.cds, genome, proteins, checkpoint)
        if mode.runs_snap and snap_allowed:
            driver = Driver(root, options | {"tools": versions | tools.preflight(SNAP_TOOLS)})
    config = Inputs(*evidence_args, args.min_prot, args.lncrnamintpm, args.partial,
                    Path("mito-contigs.txt"), Path("input-external.gff3") if args.cds else None, mode)
    if mode is EvidenceMode.PROTEIN_ONLY:
        alignment = checkpoint.get(config.protein_alignment.name)
        if alignment is None or not nonempty(alignment):
            raise RuntimeError("No protein alignments or external CDSs found, please check your inputs!")

    work = Workspace(driver, config, checkpoint | _supplied_files(args, config, genome, proteins, scratch))
    runs_snap = mode.runs_snap and snap_allowed
    _merge(work, tools, args.debug, runs_snap)
    if runs_snap:
        _ab_initio(work, tools, args.debug)
    _finalize(work, tools, args)


def _supplied_files(args: argparse.Namespace, config: Inputs, genome: Path, proteins: Path | None,
                    scratch: Path) -> dict[str, Path]:
    files = {config.genome.name: genome}
    if proteins:
        files[proteins.name] = proteins
    if config.external:
        files[config.external.name] = args.cds.resolve()
    if args.mito_contigs:
        files[config.mito.name] = args.mito_contigs.resolve()
    else:
        files[config.mito.name] = scratch / "empty-mito-contigs.txt"
        files[config.mito.name].touch()
    return files


def _merge(work: Workspace, tools: Tools, debug: bool, runs_snap: bool) -> None:
    config = work.config
    writes = work.names(*MODELS, *MERGE_EVIDENCE)
    if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY:
        writes += (config.cds_proteins.name,)
    if debug:
        writes += work.names(*MERGE_DEBUG)
        if config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS:
            writes += (*work.names(*MERGE_EXTERNAL_DEBUG), "cds-candidates.trmap")
    # ab_initio publishes its own models under the usual names. Those of merge must stay for merge to be resumable.
    stored_as = {name: f".eviannpy/merge-{name}" for name in work.names(*MODELS)} if runs_snap else None
    work.run("merge", partial(merge.run, config, tools), tuple(work.files), writes,
             required=work.names("k.gff", "spliceFiltered.gtf", "palign.all.gff"), stored_as=stored_as)


def _ab_initio(work: Workspace, tools: Tools, debug: bool) -> None:
    config = work.config
    reads = (config.genome.name, config.mito.name, *work.names(*MODELS, *MERGE_EVIDENCE))
    if config.proteins:
        reads += (config.proteins.name,)
    if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY:
        reads += (config.cds_proteins.name,)
    work.run("ab_initio", partial(ab_initio.run, config, tools), reads,
             work.names(*MODELS, *(AB_INITIO_DEBUG if debug else ())))


def _finalize(work: Workspace, tools: Tools, args: argparse.Namespace) -> None:
    """Group the models into genes, label pseudogenes, write the sequences, then the optional annotation steps."""
    config, names = work.config, work.names
    genome_files = (config.genome.name, config.mito.name)
    work.run("loci", partial(finalize.loci, config, tools), names(*MODELS),
             names("gff", *(LOCI_DEBUG if args.debug else ())), required=names("gff"))
    annotation = names("pseudo_label.gff")
    work.run("pseudo_detect", partial(finalize.pseudogenes, config, tools), genome_files + names("gff"),
             annotation, required=annotation)
    sequences = names("proteins.fasta", "transcripts.fasta")
    work.run("build", partial(finalize.build, config, tools), genome_files + annotation, sequences)

    prefix = "pseudo_label"
    if args.functional:
        prefix = "functional_note.pseudo_label"
        swissprot = finalize.swissprot_reference(tools, args.workdir, args.swissprot).resolve()
        work.files["swissprot.fasta"] = swissprot
        noted = names(f"{prefix}.gff")
        work.run("functional", partial(finalize.functional, config, tools, swissprot),
                 (*sequences, *annotation, "swissprot.fasta"),
                 noted + names("functional_note.proteins.fasta", "functional_note.transcripts.fasta"), required=noted)
        annotation = noted
    if args.extra:
        work.files["extra.gff"] = args.extra.resolve()
        extended = names(f"{prefix}.extra.gff")
        work.run("add_external", partial(finalize.add_external, config, Path("extra.gff"), args.functional),
                 (*annotation, "extra.gff"), extended, required=extended)
