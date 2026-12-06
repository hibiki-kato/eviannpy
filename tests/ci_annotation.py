"""Generate or check the pinned annotation fixtures with installed tools."""

from argparse import ArgumentParser
from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import gzip
import io
import json
import os
import shlex
import shutil
import subprocess
import time

from compare import load
from eviannpy import UPSTREAM_PIN
from eviannpy.driver import sha256 as sha256_file
from eviannpy.io.annotation import read_features


REPOSITORY = Path(__file__).resolve().parents[1]
TESTS = REPOSITORY / "tests"
GOLDEN = TESTS / "golden" / UPSTREAM_PIN
COMMON = (
    "gtf protref.annotated.gtf spliceFiltered.gtf protref.spliceFiltered.annotated.gtf "
    "abundanceFiltered.spliceFiltered.gtf best_unused_proteins.gff u.cds.gff j_proteins.gtf "
    "palign.fixed.gff all.combined.gtf palign.all.gff protref.all.annotated.gtf "
    "protref.all.annotated.class.gff k.gff u.gff k.std.gff gff pseudo_label.gff"
).split()
SNAP = ("spliceFiltered.nomatch.gtf", "snap.combined.gtf", "snap.filtered.gff")
DOWNLOAD_FAILURE = "Downloading UniProt database failed, please obtain it manually"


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
    failure: bool = False


SCENARIOS = (
    Scenario("back-base", "core", checkpoint=True),
    Scenario("back-c", "core", checkpoint=True, cds=True),
    Scenario("front-small", "core"),
    Scenario("related-transcripts", "rna", rna=None, related=True),
    Scenario("single-sample", "rna", rna="single_sample"),
    Scenario("isoseq", "rna", rna="isoseq"),
    Scenario("mix", "rna", rna="mix"),
    Scenario("external-cds-only", "options", rna="single_sample", proteins=False, cds=True),
    Scenario("missing-coding-input", "options", rna="single_sample", proteins=False, failure=True),
    Scenario("functional-options", "options", functional=True),
)


@dataclass(frozen=True)
class Fixtures:
    genome: Path
    proteins: Path
    checkpoint: Path
    external: Path
    rna: dict[str, Path]
    branches: Path
    mock_bin: Path


def _decompress(source: Path, destination: Path) -> None:
    with gzip.open(source, "rb") as compressed, destination.open("wb") as output:
        shutil.copyfileobj(compressed, output)


def _rna_manifest(source: Path, destination: Path) -> Path:
    with source.open() as readings, destination.open("w") as output:
        for line in readings:
            *paths, tag = line.split()
            print(*(str((source.parent / path).resolve()) for path in paths), tag, file=output)
    return destination


def _prepare(root: Path) -> Fixtures:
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
    mock = root / "mock-bin"
    mock.mkdir()
    shutil.copyfile(TESTS / "mock_wget.sh", mock / "wget")
    (mock / "wget").chmod(0o755)
    return Fixtures(genome, proteins, checkpoint, external, rna, branches, mock)


def _upstream(root: Path) -> Path:
    source = REPOSITORY / "upstream" / "eviann"
    pin = subprocess.check_output(["git", "-C", source, "rev-parse", "HEAD"], text=True).strip()
    if pin != UPSTREAM_PIN:
        raise ValueError(f"Upstream checkout is at {pin}, expected {UPSTREAM_PIN}")
    staged = root / "upstream"
    staged.mkdir()
    archive = subprocess.check_output(["git", "-C", source, "archive", UPSTREAM_PIN, "src"])
    subprocess.run(["tar", "-x", "-C", staged], input=archive, check=True)
    for path in (staged / "src").iterdir():
        if path.is_file():
            path.chmod(path.stat().st_mode | 0o100)
    for name in ("ufasta", "stringtie", "TransDecoder.LongOrfs", "TransDecoder.Predict"):
        resolved = shutil.which(name)
        if not resolved:
            raise ValueError(f"Cannot find {name} on PATH")
        (staged / "src" / name).symlink_to(resolved)
    return staged / "src" / "eviann.sh"


def _run(root: Path, scenario: Scenario, fixtures: Fixtures,
         upstream: Path | None, threads: int) -> Path:
    work = root / scenario.name
    work.mkdir()
    tmp = work / "tmp"
    tmp.mkdir()
    args = ["-g", str(fixtures.genome), "-t", str(threads), "--debug"]
    if scenario.proteins:
        args.extend(("-p", str(fixtures.proteins)))
    if scenario.rna is not None:
        args.extend(("-r", str(fixtures.rna[scenario.rna])))
    if scenario.related:
        args.extend(("-e", str(fixtures.genome.with_name("related_transcripts.fasta"))))
    if scenario.cds:
        args.extend(("-c", str(fixtures.external)))
    if scenario.functional:
        args.extend((
            "-f", "--extra", str(fixtures.branches / "extra_features.gff3"),
            "--partial", "--lncrnamintpm", "40", "--mito_contigs", str(fixtures.branches / "mito_contigs.txt"),
            "-m", "25000",
        ))
    if scenario.checkpoint:
        if upstream is None:
            args.extend(("--checkpoint", str(fixtures.checkpoint)))
        else:
            for path in fixtures.checkpoint.iterdir():
                if path.name != "manifest.json":
                    shutil.copyfile(path, work / path.name)
    command = (["bash", str(upstream)] if upstream else ["eviannpy"]) + args
    env = os.environ | {
        "PERL_HASH_SEED": "0", "PERL_PERTURB_KEYS": "0", "LC_ALL": "C", "TMPDIR": str(tmp),
        "PATH": f"{fixtures.mock_bin}{os.pathsep}{os.environ.get('PATH', '')}",
        "EVIANN_TEST_WGET_LOG": str(work / "download.log"),
        "EVIANN_TEST_SWISSPROT": str(fixtures.branches / "swissprot_subset.fasta.gz") if scenario.functional else "",
    }
    (work / "command.txt").write_text(shlex.join(command) + "\n")
    print(f"Running {scenario.name}", flush=True)
    start = time.monotonic()
    log = work / "run.log"
    with log.open("wb") as output:
        result = subprocess.run(command, cwd=work, env=env, stdout=output, stderr=subprocess.STDOUT, check=False)
    elapsed = time.monotonic() - start
    (work / "wall-seconds").write_text(f"{elapsed:.2f}\n")
    downloads = work / "download.log"
    if (scenario.functional or scenario.failure) and (
        not downloads.exists() or len(downloads.read_text().splitlines()) != 1
    ):
        raise RuntimeError(f"{scenario.name} must make exactly one mocked Swiss-Prot request. See {log}")
    if not (scenario.functional or scenario.failure) and downloads.exists():
        raise RuntimeError(f"{scenario.name} made an unexpected download request. See {log}")
    if scenario.failure:
        if result.returncode == 1 and DOWNLOAD_FAILURE in log.read_text():
            (work / "expected-error.txt").write_text(DOWNLOAD_FAILURE + "\n")
            print(f"{scenario.name} rejected the missing evidence in {elapsed:.2f} s", flush=True)
            return work
        raise RuntimeError(f"{scenario.name} did not produce the upstream error. See {log}")
    if result.returncode or not (work / "merge.success").is_file():
        print("\n".join(log.read_text().splitlines()[-60:]))
        raise RuntimeError(f"{scenario.name} annotation failed. See {log}")
    print(f"{scenario.name} finished in {elapsed:.2f} s", flush=True)
    return work


def _serialized(value: object) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def _fasta_records(path: Path, *, notes: bool = False) -> list[str]:
    hashes = []
    sequence = bytearray()
    header = None

    def record():
        digest = sha256(sequence).hexdigest()
        if notes:
            tail = header.partition(b'Name:"')[2]
            note = tail.rpartition(b'"')[0].decode()
            return _serialized((digest, note))
        return digest

    with path.open("rb") as stream:
        for line in stream:
            if line.startswith(b">"):
                if header is not None:
                    hashes.append(record())
                sequence.clear()
                header = line
            else:
                sequence.extend(line.strip())
    if header is not None:
        hashes.append(record())
    return hashes


def snapshot(work: Path, scenario: Scenario, *, resolve_snap: bool = False,
             resolve_trimmed: bool = False, functional_notes: bool = False) -> dict[str, list[str]]:
    if scenario.failure:
        return {"error": (work / "expected-error.txt").read_text().splitlines()}
    annotation = [f"genome.fna.{suffix}" for suffix in COMMON]
    if not (scenario.proteins and scenario.cds):
        annotation.extend(f"genome.fna.{suffix}" for suffix in SNAP)
    if not scenario.checkpoint:
        samples = {"small": 5, "isoseq": 2}.get(scenario.rna, 1)
        names = range(samples)
        first = 0 if scenario.related else 1
        annotation.extend(f"tissue{i + first}.bam.sorted.bam.gtf" for i in names)
        annotation.append("genome.fna.merged.gtf")
        if scenario.proteins:
            annotation.append("genome.fna.soct.faa.uniq.palign.gff")
    if scenario.functional:
        annotation.extend(("genome.fna.functional_note.pseudo_label.gff",
                           "genome.fna.functional_note.pseudo_label.extra.gff"))
    references, result = {}, {}
    if scenario.suite == "rna" or resolve_trimmed and not scenario.checkpoint:
        merged = load(work / "genome.fna.merged.gtf", intermediate=True)
        references["evidence_transcript_id"] = {
            model.id: (model.location, model.exons, model.id.partition(":")[2])
            for model in merged["transcript"]
        }
        if resolve_trimmed:
            trimmed = load(work / "genome.fna.spliceFiltered.gtf", intermediate=True)
            for model in trimmed["transcript"]:
                references["evidence_transcript_id"].setdefault(
                    model.id, (model.location, model.exons, model.id.partition(":")[2]),
                )
            result.setdefault("snapshot_options", []).append("resolve_trimmed")
    snap = work / "genome.fna.snap.filtered.gff"
    if resolve_snap and snap.exists():
        references["evidence_protein_id"] = {
            model.id: (model.location, model.cds)
            for model in load(snap, intermediate=True)["cds"]
        }
        result.setdefault("snapshot_options", []).append("resolve_snap")
    for name in annotation:
        if name in {"genome.fna.u.cds.gff", "genome.fna.best_unused_proteins.gff"} and not (work / name).exists():
            result[name] = []
            continue
        models = load(work / name, intermediate=".pseudo_label" not in name, evidence_references=references)
        result[name] = sorted(_serialized((kind, model.key)) for kind, records in models.items() for model in records)
    sequences = ["genome.fna.proteins.fasta", "genome.fna.transcripts.fasta"]
    if scenario.functional:
        sequences.extend(("genome.fna.functional_note.proteins.fasta", "genome.fna.functional_note.transcripts.fasta"))
        if functional_notes:
            result.setdefault("snapshot_options", []).append("functional_notes")
            for suffix in ("pseudo_label.gff", "pseudo_label.extra.gff"):
                name = f"genome.fna.functional_note.{suffix}"
                result[f"{name}#notes"] = sorted(
                    _serialized((row.kind, row.seqid, row.strand, row.start, row.end, row.attrs.get("Note")))
                    for row in read_features(work / name) if row.kind in {"gene", "mRNA"}
                )
    for name in sequences:
        result[name] = sorted(_fasta_records(work / name, notes=functional_notes and ".functional_note." in name))
    if not scenario.checkpoint:
        if scenario.proteins:
            result["soct.faa.uniq"] = sorted(_fasta_records(work / "soct.faa.uniq"))
        result["genome.fna.junc.bed"] = sorted((work / "genome.fna.junc.bed").read_text().splitlines())
    return result


def delta(expected: dict[str, list[str]], actual: dict[str, list[str]]) -> dict:
    changes = {}
    for name in sorted(expected.keys() | actual.keys()):
        base, query = Counter(expected.get(name, ())), Counter(actual.get(name, ()))
        missing = sorted((base - query).elements())
        added = sorted((query - base).elements())
        if missing or added or (name in expected) != (name in actual):
            changes[name] = {"upstream_only": missing, "eviannpy_only": added}
    return changes


def fingerprint(changes: dict) -> dict:
    return {
        name: {
            "upstream_only": len(change["upstream_only"]),
            "eviannpy_only": len(change["eviannpy_only"]),
            "sha256": sha256(_serialized(change).encode()).hexdigest(),
        }
        for name, change in changes.items()
    }


def _write_golden(path: Path, records: dict) -> None:
    with path.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
        with io.TextIOWrapper(compressed, encoding="utf-8") as output:
            json.dump(records, output, sort_keys=True, separators=(",", ":"))
            output.write("\n")


def main() -> int:
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("generate", "check"))
    parser.add_argument("workdir", type=Path)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--suite", choices=("all", "core", "rna", "options"), default="all")
    parser.add_argument("--case", action="append", choices=[scenario.name for scenario in SCENARIOS],
                        help="Run only the selected case. May be repeated.")
    parser.add_argument("--output", type=Path, default=GOLDEN, help="Golden directory")
    args = parser.parse_args()
    root = args.workdir.resolve()
    root.mkdir(parents=True)
    ingredients = _prepare(root)
    generation = args.mode == "generate"
    upstream = _upstream(root) if generation else None
    allowances = {}
    if generation:
        args.output.mkdir(parents=True, exist_ok=True)
    else:
        allowances = json.loads((args.output / "accepted.json").read_text())

    ok = True
    for scenario in SCENARIOS:
        if args.suite != "all" and scenario.suite != args.suite:
            continue
        if args.case and scenario.name not in args.case:
            continue
        work = _run(root, scenario, ingredients, upstream, args.threads)
        path = args.output / f"{scenario.name}.json.gz"
        if generation:
            _write_golden(path, snapshot(work, scenario, resolve_snap=True, resolve_trimmed=True,
                                         functional_notes=True))
            continue
        with gzip.open(path, "rt") as golden:
            expected = json.load(golden)
        options = expected.get("snapshot_options", ())
        actual = snapshot(work, scenario, resolve_snap="resolve_snap" in options,
                          resolve_trimmed="resolve_trimmed" in options, functional_notes="functional_notes" in options)
        changes = delta(expected, actual)
        observed = fingerprint(changes)
        approved = allowances.get(scenario.name, {})
        if observed != approved:
            print(f"{scenario.name}: unexpected annotation changes", flush=True)
            print(json.dumps({"observed": observed, "approved": approved}, indent=2))
            (work / "differences.json").write_text(json.dumps(changes, indent=2) + "\n")
            for name, change in changes.items():
                print(f"{name}: {change['upstream_only'][:1]} / {change['eviannpy_only'][:1]}")
            ok = False
        else:
            print(f"{scenario.name}: matches golden with {len(approved)} approved changed outputs", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
