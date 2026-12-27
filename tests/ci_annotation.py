"""Run eviannpy on S. pombe and check the pinned RefSeq F1 baseline."""

from argparse import ArgumentParser
from dataclasses import dataclass, replace
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import time

from eviannpy.driver import sha256 as sha256_file
from eviannpy.io.reads import load_manifest
from eviannpy.tools import Tools


REPOSITORY = Path(__file__).resolve().parents[1]
TESTS = REPOSITORY / "tests"
BASELINE = TESTS / "f1_baseline.json"
EVALUATE = REPOSITORY / "upstream" / "eviann" / "evaluate.sh"
METRICS = {"Transcript": "transcript", "CDS": "cds", "Gene": "gene", "Coding Gene": "coding_gene"}
DOWNLOAD_FAILURE = "Downloading UniProt database failed, please obtain it manually"
SUITES = ("core", "rna", "options", "formats")


@dataclass(frozen=True)
class Scenario:
    name: str
    suite: str
    rna: str | None = "small"
    proteins: bool = True
    checkpoint: bool = False
    cds: bool = False
    related: bool = False
    functional: bool = False
    swissprot: bool = False
    error: tuple[int, str] | None = None
    repeat: bool = False  # run again with another thread count and require identical files
    debug: bool = False
    resume: bool = False  # repeat the command and require that no stage runs again


SCENARIOS = (
    Scenario("back-base", "core", checkpoint=True, debug=True),
    Scenario("back-c", "core", checkpoint=True, cds=True, debug=True),
    Scenario("front-small", "core"),
    Scenario("reads-proteins-cds", "core", rna="single_sample", cds=True),
    Scenario("related-transcripts", "rna", rna=None, related=True),
    Scenario("reads-and-related", "rna", rna="single_sample", related=True, repeat=True),
    Scenario("single-sample", "rna", rna="single_sample"),
    Scenario("isoseq", "rna", rna="isoseq"),
    Scenario("mix", "rna", rna="mix", repeat=True),
    Scenario("external-cds-only", "options", rna="single_sample", proteins=False, cds=True),
    Scenario("related-cds-only", "options", rna=None, proteins=False, cds=True, related=True),
    Scenario("swissprot-proteins", "options", rna="single_sample", proteins=False, swissprot=True),
    Scenario("missing-coding-input", "options", rna="single_sample", proteins=False,
             error=(1, DOWNLOAD_FAILURE)),
    Scenario("missing-transcript-input", "options", rna=None,
             error=(2, "supply an RNA manifest with -r or related transcripts with -e")),
    Scenario("functional-options", "options", functional=True, resume=True),
    Scenario("bam", "formats", rna="bam"),
    Scenario("bam-isoseq", "formats", rna="bam_isoseq"),
    Scenario("bam-mix", "formats", rna="bam_mix"),
    Scenario("paired-fasta", "formats", rna="fasta"),
    Scenario("single-end-fastq", "formats", rna="single_end"),
)
ANNOTATIONS = {scenario.name for scenario in SCENARIOS if scenario.error is None}


@dataclass(frozen=True)
class Fixtures:
    genome: Path
    proteins: Path
    checkpoint: Path
    external: Path
    rna: dict[str, Path]
    branches: Path
    mock_bin: Path
    reference: Path


def _reference(inputs: Path) -> Path:
    source = TESTS / "data" / "spom-refseq"
    record = json.loads((source / "manifest.json").read_text())
    compressed = source / Path(record["source"]).name
    if sha256_file(compressed) != record["sha256"]:
        raise ValueError(f"RefSeq checksum differs for {compressed.name}")
    reference = inputs / "reference.gff"
    _decompress(compressed, reference)
    return reference


def _derived_reads(inputs: Path, genome: Path, rna: dict[str, Path], selected: tuple[Scenario, ...]) -> None:
    formats = {scenario.rna for scenario in selected}
    short = load_manifest(rna["single_sample"])[0].paths

    def manifest(key: str, tag: str, *paths: Path) -> None:
        rna[key] = inputs / f"{key}.txt"
        rna[key].write_text(" ".join((*map(str, paths), tag)) + "\n")

    if "single_end" in formats:
        manifest("single_end", "fastq", short[0])
    if "fasta" in formats:
        fasta = []
        for index, path in enumerate(short, 1):
            output = inputs / f"short_reads_{index}.fasta"
            with gzip.open(path, "rt") as reads, output.open("w") as stream:
                for header, sequence, _, _ in zip(reads, reads, reads, reads, strict=True):
                    stream.write(">" + header[1:] + sequence)
            fasta.append(output)
        manifest("fasta", "fasta", *fasta)
    if not formats & {"bam", "bam_isoseq", "bam_mix"}:
        return

    tools = Tools(inputs / "stage-alignments.log")

    def align_bam(command: tuple, output: Path) -> None:
        sorted_bam = output.with_suffix(".sorted.bam")
        tools.pipeline([command, ("samtools", "sort", "--no-PG", "-O", "bam", "-")], sorted_bam)
        # Aligner @PG command lines contain staging paths and process IDs.
        tools.run("samtools", "reheader", "-P", "-c", "grep -v '^@PG'", sorted_bam, stdout=output)

    paired = inputs / "short_reads.bam"
    if formats & {"bam", "bam_mix"}:
        index = inputs / "short_reads"
        tools.run("hisat2-build", "-p", 1, genome, index, stdout=inputs / "hisat2-build.log")
        align_bam(("hisat2", "-x", index, "-p", 1, "--seed", 0, "--reorder", "--min-intronlen", 20,
                   "--max-intronlen", 112210, "-1", short[0], "-2", short[1]), paired)
        if "bam" in formats:
            manifest("bam", "bam", paired)

    long = load_manifest(rna["isoseq"])[0].paths[0]
    for key, preset in (("bam_isoseq", "splice:hq"), ("bam_mix", "splice")):
        if key in formats:
            aligned = inputs / f"{key}.bam"
            align_bam(("minimap2", "-a", "-u", "f", "-x", preset, "-t", 1, "-G", 112210, genome, long), aligned)
            paths = (aligned,) if key == "bam_isoseq" else (paired, aligned)
            manifest(key, key, *paths)


def _decompress(source: Path, destination: Path) -> None:
    with gzip.open(source, "rb") as compressed, destination.open("wb") as output:
        shutil.copyfileobj(compressed, output)


def _rna_manifest(source: Path, destination: Path) -> Path:
    with source.open() as readings, destination.open("w") as output:
        for line in readings:
            *paths, tag = line.split()
            print(*(str((source.parent / path).resolve()) for path in paths), tag, file=output)
    return destination


def _prepare(root: Path, selected: tuple[Scenario, ...]) -> Fixtures:
    fixture = TESTS / "data" / "spom-small"
    inputs = root / "inputs"
    checkpoint = root / "checkpoint"
    inputs.mkdir()
    checkpoint.mkdir()
    genome, proteins, manifest = (inputs / name for name in ("genome.fna", "soct.faa", "rnaseq.txt"))
    for path in (genome, proteins):
        _decompress(fixture / f"{path.name}.gz", path)
    read_hashes = json.loads((fixture / "manifest.json").read_text())["sha256"]
    for name, expected in read_hashes.items():
        if sha256_file(fixture / name) != expected:
            raise ValueError(f"Fixture FASTQ checksum differs for {name}")
    rna = {"small": _rna_manifest(fixture / "rnaseq.txt", manifest)}

    source = TESTS / "data" / "spom-checkpoint"
    shutil.copyfile(source / "manifest.json", checkpoint / "manifest.json")
    expected = json.loads((source / "manifest.json").read_text())
    for name, digest in expected["sha256"].items():
        _decompress(source / f"{name}.gz", checkpoint / name)
        if sha256_file(checkpoint / name) != digest:
            raise ValueError(f"Checkpoint checksum differs for {name}")
    for path in (genome, proteins):
        if sha256_file(path) != expected["input_sha256"][path.name]:
            raise ValueError(f"Checkpoint input checksum differs for {path.name}")
    external = inputs / "external_cds.gff3"
    _decompress(source / "external_cds.gff3.gz", external)
    if sha256_file(external) != expected["external_cds_sha256"]:
        raise ValueError("External CDS checksum differs")
    branches = TESTS / "data" / "spom-branches"
    branch_hashes = json.loads((branches / "manifest.json").read_text())["sha256"]
    for name, digest in branch_hashes.items():
        if sha256_file(branches / name) != digest:
            raise ValueError(f"Branch fixture checksum differs for {name}")
    for name in ("single_sample", "isoseq", "mix"):
        rna[name] = _rna_manifest(branches / f"{name}.txt", inputs / f"{name}.txt")
    _decompress(branches / "related_transcripts.fasta.gz", inputs / "related_transcripts.fasta")
    _derived_reads(inputs, genome, rna, selected)
    mock = root / "mock-bin"
    mock.mkdir()
    shutil.copyfile(TESTS / "mock_wget.sh", mock / "wget")
    (mock / "wget").chmod(0o755)
    return Fixtures(genome, proteins, checkpoint, external, rna, branches, mock, _reference(inputs))


def parse_scores(output: str) -> dict[str, float]:
    matches = re.findall(r"^(Transcript|CDS|Gene|Coding Gene) Sensitivity: .* F1: (\d+(?:\.\d+)?)$",
                         output, re.MULTILINE)
    if len(matches) != len(METRICS) or {name for name, _ in matches} != METRICS.keys():
        raise ValueError("Expected four F1 scores from evaluate.sh")
    return {METRICS[name]: float(score) for name, score in matches}


def _score(work: Path, annotation: Path, fixtures: Fixtures, env: dict[str, str]) -> dict[str, float]:
    evaluation = work / "evaluation"
    evaluation.mkdir()
    for name, source in (("reference.gff", fixtures.reference), ("genome.fna", fixtures.genome),
                         ("annotation.gff", annotation)):
        (evaluation / name).symlink_to(os.path.relpath(source, evaluation))
    # The upstream script assumes its filenames contain no whitespace.
    command = ["bash", str(EVALUATE), "-r", "reference.gff", "-q", "annotation.gff", "-g", "genome.fna"]
    log = work / "evaluate.log"
    with log.open("w") as output:
        subprocess.run(command, cwd=evaluation, env=env, stdout=output, stderr=subprocess.STDOUT, check=True)
    try:
        return parse_scores(log.read_text())
    except ValueError as error:
        raise ValueError(f"{error}. See {log}") from error


def _published(work: Path) -> dict[str, str]:
    """Checksums of the annotation and evidence files. BAM headers and logs record command lines, so they are left out."""
    return {path.name: sha256_file(path) for path in sorted(work.iterdir())
            if path.suffix in {".gff", ".gtf", ".bed", ".fasta", ".pwm", ".uniq"}}


def _check_repeat(root: Path, scenario: Scenario, fixtures: Fixtures, threads: int) -> None:
    again = replace(scenario, name=f"{scenario.name}-repeat")
    other = threads + 3
    _run(root, again, fixtures, other)
    first, second = _published(root / scenario.name), _published(root / again.name)
    different = sorted(name for name in first.keys() | second.keys() if first.get(name) != second.get(name))
    if different:
        raise RuntimeError(f"{scenario.name}: {threads} and {other} threads give different {', '.join(different)}")
    print(f"{scenario.name}: {len(first)} files identical with {threads} and {other} threads", flush=True)


def _check_resume(work: Path, scenario: Scenario, command: list[str], env: dict[str, str]) -> None:
    again = subprocess.run(command, cwd=work, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    (work / "resume.log").write_text(again.stdout)
    lines = again.stdout.splitlines()
    reused = [line for line in lines if line.startswith("Reusing ")]
    if again.returncode or not reused or any(line.startswith("Running ") for line in lines):
        raise RuntimeError(f"{scenario.name}: repeating the command did not reuse every stage. See {work / 'resume.log'}")
    print(f"{scenario.name}: {len(reused)} stages reused when repeated", flush=True)


def _run(root: Path, scenario: Scenario, fixtures: Fixtures, threads: int) -> dict:
    work = root / scenario.name
    work.mkdir()
    tmp = work / "tmp"
    tmp.mkdir()
    command = ["eviannpy", "-g", str(fixtures.genome), "-t", str(threads)]
    if scenario.proteins:
        command.extend(("-p", str(fixtures.proteins)))
    if scenario.rna is not None:
        command.extend(("-r", str(fixtures.rna[scenario.rna])))
    if scenario.related:
        command.extend(("-e", str(fixtures.genome.with_name("related_transcripts.fasta"))))
    if scenario.cds:
        command.extend(("-c", str(fixtures.external)))
    if scenario.swissprot:
        command.extend(("-s", str(fixtures.proteins)))
    if scenario.functional:
        command.extend((
            "-f", "--extra", str(fixtures.branches / "extra_features.gff3"),
            "--partial", "--lncrnamintpm", "40", "--mito_contigs", str(fixtures.branches / "mito_contigs.txt"),
            "-m", "25000",
        ))
    if scenario.checkpoint:
        command.extend(("--checkpoint", str(fixtures.checkpoint)))
    if scenario.debug:
        command.append("--debug")

    downloads = work / "download.log"
    env = os.environ | {
        "PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0", "LC_ALL": "C", "TMPDIR": str(tmp),
        "PATH": f"{fixtures.mock_bin}{os.pathsep}{os.environ.get('PATH', '')}",
        "EVIANN_TEST_WGET_LOG": str(downloads),
        "EVIANN_TEST_SWISSPROT": str(fixtures.branches / "swissprot_subset.fasta.gz") if scenario.functional else "",
    }
    (work / "command.txt").write_text(shlex.join(command) + "\n")
    print(f"Running {scenario.name}", flush=True)
    started = time.monotonic()
    log = work / "run.log"
    with log.open("w") as output:
        result = subprocess.run(command, cwd=work, env=env, stdout=output, stderr=subprocess.STDOUT)

    requests = len(downloads.read_text().splitlines()) if downloads.exists() else 0
    if requests != (1 if scenario.functional or scenario.error == (1, DOWNLOAD_FAILURE) else 0):
        raise RuntimeError(f"{scenario.name}: unexpected number of mocked download requests ({requests}). See {log}")

    scores = None
    if scenario.error:
        status, message = scenario.error
        if result.returncode != status or message not in log.read_text():
            raise RuntimeError(f"{scenario.name}: expected status {status} and {message!r}. See {log}")
    else:
        if result.returncode:
            print("\n".join(log.read_text().splitlines()[-60:]))
            tool_log = work / "eviannpy.log"
            if tool_log.exists():
                print(f"--- last lines of {tool_log} ---")
                print("\n".join(tool_log.read_text(errors="replace").splitlines()[-60:]))
            raise RuntimeError(f"{scenario.name}: annotation exited {result.returncode}. See {log}")
        if scenario.resume:
            _check_resume(work, scenario, command, env)
        suffix = "functional_note.pseudo_label.extra.gff" if scenario.functional else "pseudo_label.gff"
        annotation = work / f"{fixtures.genome.name}.{suffix}"
        scores = _score(work, annotation, fixtures, env)
    elapsed = round(time.monotonic() - started, 2)
    print(f"{scenario.name}: {elapsed:.2f} s, {scores if scores is not None else 'expected error'}", flush=True)
    return {"scores": scores, "seconds": elapsed}


def _valid_scores(scores: dict) -> bool:
    return (isinstance(scores, dict) and scores.keys() == set(METRICS.values())
            and all(type(score) in (int, float) and 0 <= score <= 100 for score in scores.values()))


def _load_baseline(source: str) -> dict:
    baseline = json.loads(source)
    for name, entry in baseline.items():
        scores = {key: value for key, value in entry.items() if key != "reason"}
        if not _valid_scores(scores) or ("reason" in entry and not isinstance(entry["reason"], str)):
            raise ValueError(f"Invalid F1 baseline entry for {name}")
    return baseline


def _prior_baseline(ref: str | None) -> dict:
    if not ref:
        return {}
    path = BASELINE.relative_to(REPOSITORY)
    git = ["git", "-C", str(REPOSITORY)]
    tree = subprocess.check_output([*git, "ls-tree", ref, "--", path], text=True)
    if not tree:
        return {}
    return _load_baseline(subprocess.check_output([*git, "show", f"{ref}:{path}"], text=True))


def check_baseline(observed: dict, baseline: dict, previous: dict,
                   tolerance: float = 0.0) -> tuple[list[str], dict]:
    """Compare scores to the baseline. With a tolerance, only larger differences
    fail, and no baseline replacement is proposed."""
    errors, replacements = [], {}
    for name, scores in observed.items():
        entry = baseline[name]
        mismatches = [key for key in METRICS.values() if abs(scores[key] - entry[key]) > tolerance + 1e-9]
        if mismatches:
            for key in mismatches:
                errors.append(f"{name} {key}: baseline {entry[key]:.1f}, measured {scores[key]:.1f}")
            if not tolerance:
                replacements[name] = entry | scores
        if name in previous:
            lowered = [key for key in METRICS.values() if entry[key] < previous[name][key]]
            if lowered and not entry.get("reason", "").strip():
                errors.append(f"{name}: lowered {', '.join(lowered)} requires a non-empty reason")
    return errors, replacements


def _report(results: dict, errors: list[str], replacements: dict) -> None:
    lines = [
        "### S. pombe RefSeq F1",
        "",
        "| Scenario | Transcript | CDS | Gene | Coding gene | Wall (s) |",
        "| --- | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, result in results.items():
        scores = result["scores"]
        fields = [f"{scores[key]:.1f}" if scores else "—" for key in METRICS.values()]
        lines.append("| " + " | ".join((name, *fields, f"{result['seconds']:.2f}")) + " |")
    if errors:
        lines.extend(("", "### Baseline check failed", "", *[f"- {error}" for error in errors]))
    if replacements:
        lines.extend(("", "Replace these entries in `tests/f1_baseline.json`.",
                      "For any F1 below the base revision, add a per-scenario `reason`.",
                      "", "```json", json.dumps(replacements, indent=2), "```"))
    summary = "\n".join(lines) + "\n"
    print(summary, end="")
    if path := os.environ.get("GITHUB_STEP_SUMMARY"):
        with Path(path).open("a") as stream:
            stream.write(summary)


def main() -> int:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("run", "measure", "check"))
    parser.add_argument("workdir", type=Path)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--suite", choices=("all", *SUITES), default="all")
    parser.add_argument("--base", help="Compare baseline reductions against this Git revision")
    parser.add_argument("--baseline", type=Path, default=BASELINE)
    parser.add_argument("--tolerance", type=float, default=0.0,
                        help="Accept F1 within this distance of the baseline, for other platforms")
    args = parser.parse_args()
    if args.threads < 1:
        parser.error("--threads must be positive")

    root = args.workdir.resolve()
    selected = tuple(scenario for scenario in SCENARIOS if args.suite in ("all", scenario.suite))
    result_file = root / "results.json"
    if args.mode == "check":
        results = json.loads(result_file.read_text())
    else:
        root.mkdir(parents=True)
        fixtures = _prepare(root, selected)
        results = {scenario.name: _run(root, scenario, fixtures, args.threads) for scenario in selected}
        for scenario in selected:
            if scenario.repeat:
                _check_repeat(root, scenario, fixtures, args.threads)
        result_file.write_text(json.dumps(results, indent=2) + "\n")
    if results.keys() != {scenario.name for scenario in selected}:
        raise ValueError("Result scenarios do not match the selected suite")
    for scenario in selected:
        scores = results[scenario.name]["scores"]
        if not (scores is None if scenario.error else _valid_scores(scores)):
            raise ValueError(f"Invalid result for {scenario.name}")

    errors, replacements = [], {}
    if args.mode != "measure":
        baseline = _load_baseline(args.baseline.read_text())
        if baseline.keys() != ANNOTATIONS:
            raise ValueError("Baseline must contain exactly the scenarios that produce annotations")
        observed = {name: result["scores"] for name, result in results.items() if result["scores"] is not None}
        errors, replacements = check_baseline(observed, baseline, _prior_baseline(args.base), args.tolerance)
    _report(results, errors, replacements)
    return int(bool(errors))


if __name__ == "__main__":
    raise SystemExit(main())
