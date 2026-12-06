# Annotation comparisons

The annotation workflow runs the installed wheel and pytest on
`ubuntu-latest`. Three independent jobs cover the checkpoint and subsampled
FASTQ comparisons, the RNA input branches, and the evidence and output
options. Each job has a 30-minute limit.

The source check rejects Perl files, shebangs, and invocations in `src/`
and permits the external SNAP and TransDecoder tools. The functional
case compares GFF notes and FASTA header annotations as well as the
models and sequences.

| Suite | Cases |
| --- | --- |
| Core | Checkpoint without and with external CDSs, and a full run on the subsampled paired FASTQs. |
| RNA | Related-species transcripts, one paired RNA sample, simulated Iso-Seq, and a mixed library. |
| Options | External CDSs without proteins, missing coding evidence with an unavailable Swiss-Prot download, and functional annotation with extra features, partial models, lncRNA TPM, mitochondrial contigs, and a max-intron override. |

The branch tests mask `wget` with a local mock. The functional test supplies
a fixed Swiss-Prot subset and checks that the download path used the mock.
The missing-evidence test checks the exit status and pinned diagnostic.
[Fixture provenance](../tests/data/README.md)

## Refresh or check the goldens locally

Activate the Conda environment, install eviannpy, and provision the auxiliary
tools. Run both commands from the repository root with new scratch directories.

```sh
bash scripts/make_golden.sh /path/to/scratch/upstream
python tests/ci_annotation.py check /path/to/scratch/python
```

The generator verifies the submodule pin and writes compressed snapshots
under `tests/golden/<upstream-sha>/`, using Perl hash seed and perturbation
`0/0`. The checker compares exon and CDS chains, locus membership, and the
content attributes. It keeps native IDs in outputs and resolves parent
relationships before comparing intermediate content. It also compares
FASTA sequences as multisets, and junction BED records on full-read paths.

[`accepted.json`](../tests/golden/f39cb9b46e1065c0746a944686d78152de884f5e/accepted.json)
contains counts and fingerprints of specifically approved record changes.
The checker fails when an approved difference changes, when an extra
difference appears, or when an expected difference disappears. Review
new differences with RefSeq and update the log before adjusting the
fingerprints. [Known differences](known_differences.md)

## Upstream watcher

The daily job fetches upstream main and compares it with the submodule
gitlink. A new head opens an issue in eviannpy with its commits, changed
files, and affected stages. It skips a SHA covered by an open issue. The
stage map connects helper paths and pinned driver line ranges to stages.
[Stage map](stage_map.md#upstream-file-mappings-for-the-watcher)
