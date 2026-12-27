# Continuous integration

The annotation workflow creates the conda environment from
`environment.yml`, builds and installs the wheel on `ubuntu-latest`,
runs pytest, and checks the source tree for Perl.

| Suite job | Coverage |
| --- | --- |
| Compare core | Both checkpoints, subsampled paired reads, and fresh paired reads with proteins and external CDSs. |
| Compare rna | Related transcripts alone and with reads, one paired library, simulated Iso-Seq with a separate paired library, and a mixed library. |
| Compare options | External CDSs with reads or related transcripts, local `-s` protein fallback, both missing-input errors, and functional and extra-feature options. |
| Compare formats | Paired BAM, Iso-Seq BAM, mixed BAMs, paired FASTA, and single-end FASTQ. |

A separate `macOS core` job runs pytest and the core suite on
`macos-latest` with a 45-minute timeout. It accepts each F1 within 0.2
of the Linux baseline (`--tolerance 0.2`). On macOS, the annotations
match Linux in structure. Upstream `evaluate.sh`, however, keeps 5,115
rather than 5,126 RefSeq transcripts as the reference there, which
moves the scores by about 0.1. The job is not part of `Annotation
result`, so it does not block merging.

Each suite job has a 30-minute timeout. The formats job derives its files from the
existing read fixtures. It aligns the BAM inputs single-threaded, sorts
them by coordinate, and removes program headers that contain staging paths.
The rna job runs `reads-and-related` and `mix` a second time with three more
threads and fails unless every GFF, GTF, BED, FASTA, and splice-model file is
identical. The two checkpoint runs use `--debug`, so a missing debug file fails
them. The functional test repeats its command and fails if any stage runs
again. The two download-path tests use a local `wget` mock. The functional test
provides a small Swiss-Prot subset. The
missing-coding-input test expects status 1 and the download failure message.
The missing-transcript-input test expects status 2 and the missing RNA/EST
message. [Fixture provenance](../tests/data/README.md)

The workflow runs on pull requests, not on pushes. main accepts changes
only through PRs, and the ruleset requires a PR to be up to date with main
before it merges, so the merged tree is the tree its PR run tested.

A first job compares the checked-out PR merge commit to the PR base.
Changes entirely within
`docs/`, `example/`, or Markdown files skip the four annotation jobs.
Any change to `src/`, `tests/`, `scripts/`, `.github/`, `environment.yml`,
`pyproject.toml`, or the upstream submodule runs all four, including Markdown
changes under those directories. A weekly run on Mondays at 05:37 UTC
and manual runs (`workflow_dispatch`) cover every case.

The ruleset requires one check, `Annotation result`. It passes when every
suite job passes, or when all of them were skipped for a documentation-only
change. A skipped matrix job reports its name with the matrix expression
unexpanded, so the suite names themselves cannot be required checks.
[GitHub required checks](https://docs.github.com/en/pull-requests/how-tos/merge-and-close-pull-requests/troubleshooting-required-status-checks#handling-skipped-but-required-checks)

## RefSeq F1 baseline

For each annotation case, CI scores the final GFF with the pinned upstream
`evaluate.sh` and the bundled, checksum-verified S. pombe RefSeq release.
For the functional case, this is the GFF after `--extra` and functional
annotation. The four F1 values must equal the scenario's entry in
[`tests/f1_baseline.json`](../tests/f1_baseline.json), at the precision
reported by the evaluator. The upstream snapshots remain available as
historical comparison records.

When a score changes, copy the affected JSON entry from that job's summary
into the baseline file. A lower value than the base revision requires a
non-empty `reason` in the same scenario entry. Include the reason with
the baseline change so reviewers can assess the trade-off. PRs compare
against their base revision.

The S. pombe scores guard against regressions on one small genome. A PR
claiming an annotation improvement must also report an evaluation on a
second genome, for example D. melanogaster.

## Run locally

Activate the eviannpy Conda environment, install the package, put the
auxiliary tools on `PATH`, and initialize the upstream submodule. Use a
new scratch directory for each run.

```sh
python -m pytest -q
python scripts/check_no_perl.py
python tests/ci_annotation.py run /path/to/scratch/check --base origin/main
```

For one job, add `--suite core`, `--suite rna`, `--suite options`, or
`--suite formats`. `measure` reports the four F1 values and timings without
checking the baseline. `check` checks that directory's saved `results.json`
without rerunning tools. Use the same suite selection for both commands.

## Upstream watcher

The daily job fetches upstream main and compares it with the submodule
gitlink. A new head opens an issue in eviannpy with its commits, changed
files, and affected stages. It skips a SHA covered by an open issue. The
stage map connects helper paths and pinned driver line ranges to stages.
[Stage map](stage_map.md#upstream-file-mappings-for-the-watcher)
