# eviannpy

An unofficial Python reimplementation of [EviAnn](https://github.com/alekseyzimin/eviann),
built to be easy to read, debug, and extend. Based on upstream `83de07c`,
with annotation differences evaluated against RefSeq.

[Measured differences](docs/known_differences.md) · [Upstream findings](docs/upstream_findings.md) ·
[Original paper: Zimin et al. (2026)](https://doi.org/10.1038/s41592-026-03156-0)

© 2026 eviannpy contributors; original EviAnn © its authors. [GPL-3.0-only](LICENSE).

## Install

From a clone of this repository, install the external tools, pinned in
one conda environment, and the Python package. Linux and macOS are
supported.

```sh
git submodule update --init
conda create --file environment.yml --strict-channel-priority --yes
conda activate eviannpy
python -m pip install -e .
```

The [toolchain notes](docs/toolchain.md) list where eviannpy's tools
differ from those bundled with upstream EviAnn. The Python runtime
dependency is NumPy.

## Tutorial

The [tutorial](example/tutorial.md) runs every input type and option on
the bundled *S. pombe* data, about a minute per run.

## Annotate from reads

```sh
eviannpy --workdir /path/to/run -g genome.fna -p proteins.faa -r rnaseq.txt -t 8
```

Each line of the RNA manifest describes one library. Put the read paths
first, followed by the input type. For example, a paired library has
`reads_1.fq.gz reads_2.fq.gz fastq`. Relative paths resolve from the
manifest directory. The [S. pombe fixture](tests/data/spom-small/README.md)
contains a five-library example.

## Annotate a checkpoint

```sh
eviannpy --checkpoint /path/to/evidence --workdir /path/to/run \
  -g genome.fna -p proteins.faa -t 8 --debug
```

The checkpoint supplies the assembled transcripts, junction counts, and
protein alignments with a `manifest.json` of file checksums. The command
starts at EviAnn's merge stage and writes `<genome>.pseudo_label.gff` and
its FASTA exports. Supply `-c external_cds.gff3` to include external CDS
evidence. eviannpy verifies the checkpoint and writes each stage's checksum
marker after publishing its outputs.

## More options

Run `eviannpy --help` for the full evidence and output options. See
[continuous integration](docs/ci.md) for the RefSeq F1 checks and baseline
update procedure, and [CITATION.cff](CITATION.cff) for citation
metadata.
