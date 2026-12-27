import argparse
from pathlib import Path
import sys

from . import UPSTREAM_PIN, __version__
from .driver import load_checkpoint, lock_workdir, nonempty
from .memory import limit_run
from .pipeline import annotate
from .stages.finalize import swissprot_reference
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
                proteins = swissprot_reference(tools, args.workdir, args.swissprot)
            checkpoint = load_checkpoint(args.checkpoint, genome, proteins) if args.checkpoint else None
            annotate(args, genome, proteins, checkpoint, tools)
    except (OSError, RuntimeError, ValueError, KeyError) as error:
        print(f"eviannpy: {error}", file=sys.stderr)
        return 1
    return 0
