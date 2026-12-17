import argparse
from functools import partial
from pathlib import Path
import json
import math
import sys

from . import UPSTREAM_PIN, __version__
from .driver import Driver, Stage, load_checkpoint, lock_workdir, nonempty
from .heuristics import SNAP_MAX_DERIVED_INTRON
from .io import fasta
from .io.reads import load_manifest
from .memory import limit_run
from .stages import ab_initio, evidence, finalize, merge
from .stages.common import EvidenceInputs, EvidenceMode, Inputs
from .tools import Tools


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(description="Build an EviAnn annotation from RNA reads and protein evidence.")
    result.add_argument("-g", "--genome", type=Path, required=True)
    result.add_argument("-p", "--proteins", type=Path)
    result.add_argument("-r", "--rnaseq", type=Path)
    result.add_argument("-e", "--est", type=Path)
    result.add_argument("-c", "--cds", type=Path)
    result.add_argument("-t", "--threads", type=int, default=8)
    result.add_argument("-m", "--max-intron", type=int, default=1)
    result.add_argument("--max-ram", type=int, metavar="GB",
                        help="RAM limit for the run, tools included; 0 for none (default: what the system can spare now)")
    result.add_argument("-d", "--ploidy", type=int, default=2)
    result.add_argument("-s", "--swissprot", type=Path)
    result.add_argument("-f", "--functional", action="store_true")
    result.add_argument("--partial", action="store_true")
    result.add_argument("--lncrnamintpm", type=float, default=0.0)
    result.add_argument("--min_prot", type=int, default=75)
    result.add_argument("--mito_contigs", type=Path)
    result.add_argument("--extra", type=Path)
    result.add_argument("--debug", action="store_true")
    result.add_argument("--verbose", action="store_true")
    result.add_argument("--tool-dir", type=Path)
    result.add_argument("--checkpoint", type=Path, help="Reuse a front-half evidence directory with manifest.json")
    result.add_argument("--workdir", type=Path, default=Path.cwd(), help="Directory for annotation and resume markers")
    result.add_argument("--version", action="version", version=f"eviannpy {__version__} (upstream {UPSTREAM_PIN[:7]})")
    return result


def _max_intron(genome: Path, requested: int, ploidy: int) -> int:
    if requested > 1:
        return requested
    size = fasta.total_length(genome)
    return max(100_000, int(math.sqrt(size / 1000 / (ploidy if ploidy > 0 else 2) * 2) * 1000))


def _genome_allows_snap(requested_intron: int, max_intron: int) -> bool:
    """DAB: only an intron limit derived from the genome size switches SNAP off; one set with -m never does."""
    return requested_intron > 1 or max_intron <= SNAP_MAX_DERIVED_INTRON


def _outputs(config: Inputs, suffixes: str) -> dict[str, str]:
    return {config.file(suffix).name: config.file(suffix).name for suffix in suffixes.split()}


def _stage(driver: Driver, name: str, action, inputs: dict[str, Path],
           outputs: dict[str, str], nonempty_outputs=()) -> None:
    driver.run(Stage(name, action, inputs, outputs, frozenset(nonempty_outputs)))


def _evidence_mode(external: Path | None, genome: Path, proteins: Path | None,
                   checkpoint: dict[str, Path] | None) -> EvidenceMode | None:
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


def _annotate(args: argparse.Namespace, genome: Path, proteins: Path | None,
              checkpoint: dict[str, Path] | None, tools: Tools) -> None:
    root = args.workdir
    tools.env.setdefault("PERL_HASH_SEED", "0")
    tools.env.setdefault("PERL_PERTURB_KEYS", "0")
    scratch = root / ".eviannpy"
    scratch.mkdir(exist_ok=True)
    tools.env["TMPDIR"] = str(scratch)
    names = {"gffread", "gffcompare", "blastp", "makeblastdb",
             "TransDecoder.LongOrfs", "TransDecoder.Predict", "trmap"}
    libraries = []
    manifest = args.rnaseq.resolve() if args.rnaseq else None
    related = args.est.resolve() if args.est else None
    if checkpoint is None:
        libraries = load_manifest(manifest) if manifest else []
        names |= evidence.required_tools(libraries, related)
    snap_tools = {"snap", "fathom", "forge", "gff3_to_zff.pl", "hmm-assembler.pl"}
    mode = _evidence_mode(args.cds, genome, proteins, checkpoint)
    max_intron = _max_intron(genome, args.max_intron, args.ploidy)
    snap_allowed = _genome_allows_snap(args.max_intron, max_intron)
    if not snap_allowed:
        print(f"Genome too big (maximum intron {max_intron}): skipping ab initio gene finding", flush=True)
    if mode is not None and mode.runs_snap and snap_allowed:
        names |= snap_tools
    versions = tools.preflight(names)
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
    evidence_args = (Path(genome.name), Path(proteins.name) if proteins else None, args.threads, options["max_intron"])
    if checkpoint is None:
        checkpoint = evidence.prepare(driver, EvidenceInputs(*evidence_args), tools, genome, proteins,
                                      libraries, manifest, related)
    if mode is None:
        # Fresh protein alignments can be empty even when both inputs were supplied.
        mode = _evidence_mode(args.cds, genome, proteins, checkpoint)
        if mode.runs_snap and snap_allowed:
            driver = Driver(root, options | {"tools": versions | tools.preflight(snap_tools)})
    runs_snap = mode.runs_snap and snap_allowed
    config = Inputs(*evidence_args, args.min_prot, args.lncrnamintpm, args.partial,
                    Path("mito-contigs.txt"), Path("input-external.gff3") if args.cds else None, mode)
    if config.mode is EvidenceMode.PROTEIN_ONLY:
        raw_alignment = checkpoint.get(config.protein_alignment.name)
        if raw_alignment is None or not nonempty(raw_alignment):
            raise RuntimeError("No protein alignments or external CDSs found, please check your inputs!")
    common = {genome.name: genome}
    if args.mito_contigs:
        common[str(config.mito)] = args.mito_contigs.resolve()
    else:
        mito = scratch / "empty-mito-contigs.txt"
        mito.touch()
        common[str(config.mito)] = mito
    protein_input = {proteins.name: proteins} if proteins else {}
    merged_inputs = checkpoint | common | protein_input
    if config.external:
        merged_inputs[str(config.external)] = args.cds.resolve()
    essentials = _outputs(config, "k.gff u.gff palign.fixed.gff palign.all.gff spliceFiltered.gtf "
                         "all.combined.gtf protref.all.annotated.class.gff coding.pwm fixed_cds.txt")
    merge_outputs = essentials.copy()
    if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY:
        predicted = config.cds_proteins.name
        merge_outputs[predicted] = predicted
    if runs_snap:
        for suffix in ("k.gff", "u.gff"):
            name = config.file(suffix).name
            merge_outputs[name] = f".eviannpy/merge-{name}"
    if args.debug:
        merge_outputs |= _outputs(
            config, "gtf protref.annotated.gtf num_introns.txt neg.pwm transcript_splice_scores.txt "
            "WAM_THRESHOLD.txt protref.spliceFiltered.annotated.gtf abundanceFiltered.spliceFiltered.gtf "
            "best_unused_proteins.gff u.cds.gff j_proteins.gtf protref.all.annotated.gtf broken_ref.faa "
            "good_cds.fa broken_cds.fa broken_cds.blastp",
        )
        if config.mode is EvidenceMode.PROTEIN_AND_EXTERNAL_CDS:
            merge_outputs |= _outputs(config, "protref.all.selected.gtf protref.all.selected.class.gff")
            merge_outputs["cds-candidates.trmap"] = "cds-candidates.trmap"
    _stage(driver, "merge", partial(merge.run, config, tools), merged_inputs, merge_outputs,
           _outputs(config, "k.gff spliceFiltered.gtf palign.all.gff"))

    if runs_snap:
        snap_inputs = common | protein_input | {
            name: root / merge_outputs[name] for name in essentials
        }
        if config.mode is EvidenceMode.EXTERNAL_CDS_ONLY:
            snap_inputs[predicted] = root / predicted
        snap_outputs = _outputs(config, "k.gff u.gff")
        if args.debug:
            snap_outputs |= _outputs(config, "snap.combined.gtf snap.filtered.gff spliceFiltered.nomatch.gtf")
        _stage(driver, "ab_initio", partial(ab_initio.run, config, tools), snap_inputs, snap_outputs)

    def published(suffixes: str) -> dict[str, Path]:
        return {name: root / name for name in _outputs(config, suffixes)}

    locus_outputs = _outputs(config, "gff k.std.gff locus_transcripts" if args.debug else "gff")
    _stage(driver, "loci", partial(finalize.loci, config, tools), published("k.gff u.gff"), locus_outputs,
           _outputs(config, "gff"))
    pseudo_outputs = _outputs(config, "pseudo_label.gff")
    _stage(driver, "pseudo_detect", partial(finalize.pseudogenes, config, tools), common | published("gff"),
           pseudo_outputs, pseudo_outputs)
    fasta_outputs = _outputs(config, "proteins.fasta transcripts.fasta")
    _stage(driver, "build", partial(finalize.build, config, tools), common | published("pseudo_label.gff"),
           fasta_outputs)

    annotation_prefix = "pseudo_label"
    if args.functional:
        swissprot = finalize.swissprot_reference(tools, root, args.swissprot)
        annotation_prefix = "functional_note.pseudo_label"
        functional_outputs = _outputs(config, "functional_note.pseudo_label.gff functional_note.proteins.fasta "
                                      "functional_note.transcripts.fasta")
        _stage(driver, "functional", partial(finalize.functional, config, tools, swissprot.resolve()),
               published("proteins.fasta transcripts.fasta pseudo_label.gff") | {"swissprot.fasta": swissprot.resolve()},
               functional_outputs, _outputs(config, "functional_note.pseudo_label.gff"))
    if args.extra:
        extra_outputs = _outputs(config, annotation_prefix + ".extra.gff")
        _stage(driver, "add_external", partial(finalize.add_external, config, Path("extra.gff"), args.functional),
               published(annotation_prefix + ".gff") | {"extra.gff": args.extra.resolve()},
               extra_outputs, extra_outputs)


def main(argv: list[str] | None = None) -> int:
    cli = parser()
    args = cli.parse_args(argv)
    if args.threads < 1 or args.min_prot < 1:
        cli.error("thread count and minimum protein length must be positive")
    if args.max_ram is not None and args.max_ram < 0:
        cli.error("--max-ram must not be negative")
    args.workdir = args.workdir.resolve()
    if args.checkpoint:
        args.checkpoint = args.checkpoint.resolve()
        if args.workdir.is_relative_to(args.checkpoint):
            cli.error("the work directory must be separate from the shared evidence checkpoint")
    elif not (args.rnaseq or args.est):
        cli.error("supply an RNA manifest with -r or related transcripts with -e")
    if args.tool_dir:
        args.tool_dir = args.tool_dir.resolve()
    try:
        # The limit can replace this process, so a caller that passes argv gets it only on request.
        if argv is None or args.max_ram is not None:
            limit_run(args.max_ram, sys.argv[1:] if argv is None else argv)
        for source in (args.genome, args.proteins, args.rnaseq, args.est, args.cds,
                       args.mito_contigs, args.swissprot, args.extra):
            if source and not nonempty(source):
                raise ValueError(f"Input file is empty or missing: {source}")
        genome = args.genome.resolve()
        with lock_workdir(args.workdir):
            tools = Tools(args.workdir / "eviannpy.log", args.tool_dir, args.verbose)
            proteins = args.proteins.resolve() if args.proteins else None
            if proteins is None and args.cds is None:
                proteins = finalize.swissprot_reference(tools, args.workdir, args.swissprot)
            checkpoint = load_checkpoint(args.checkpoint, genome, proteins) if args.checkpoint else None
            _annotate(args, genome, proteins, checkpoint, tools)
    except (OSError, RuntimeError, ValueError, KeyError) as error:
        print(f"eviannpy: {error}", file=sys.stderr)
        return 1
    return 0
