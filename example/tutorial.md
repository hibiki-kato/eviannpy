# Tutorial

This tutorial annotates the fission yeast *Schizosaccharomyces pombe*
genome (12.6 Mb) with the data bundled in `tests/data`. Each run takes
about a minute on eight threads. Times and scores below are from those
runs.

## 0. Setup

Install eviannpy and its external tools as described in the
[repository README](../README.md#install). Then, from the repository root,
stage the data. The script decompresses the bundled files and writes RNA
manifests with absolute paths. Data and runs go
to `example/work/`, which git ignores (about 500 MB after all runs):

```sh
bash example/prepare_data.sh example/work/data
export REPO=$PWD DATA=$PWD/example/work/data RUNS=$PWD/example/work/runs
```

| File in `$DATA` | Content |
| --- | --- |
| `genome.fna` | *S. pombe* RefSeq assembly GCF_000002945.2 |
| `soct.faa` | RefSeq proteins of the related species *S. octosporus* |
| `rnaseq.txt` | Manifest of five paired RNA-seq libraries (a 1/128 subsample of DDBJ DRR099430, DRR099431, DRR099432, DRR099439, and DRR099440) |
| `single_sample.txt` | Manifest with one of those libraries |
| `isoseq.txt`, `mix.txt` | Manifests with simulated long reads, alone or mixed with one short-read library |
| `related_transcripts.fasta` | *S. octosporus* transcripts |
| `external_cds.gff3` | CDS annotations to merge with the evidence |
| `swissprot_subset.fasta` | 96 Swiss-Prot proteins for the functional notes |
| `extra_features.gff3`, `mito_contigs.txt` | Inputs for [section 6](#6-options) |

## 1. Inputs

| Option | Input |
| --- | --- |
| `-g` | Genome FASTA, soft-masked or not |
| `-r` | RNA read manifest, one library per line |
| `-e` | Assembled transcripts of a related species |
| `-p` | Proteins of related species; several species work better than one |
| `-c` | CDS models for this genome (gene or transcript, exon, and CDS records), e.g. an earlier annotation |

You need `-r` or `-e`, and usually `-p`. Without `-p` and `-c`, UniProt
Swiss-Prot is downloaded and used as the protein evidence.

Each manifest line lists the read files of one library, then its type.
Relative paths resolve from the manifest's directory. `$DATA/rnaseq.txt`:

```text
/path/DRR099430_1.fastq.gz /path/DRR099430_2.fastq.gz fastq
/path/DRR099431_1.fastq.gz /path/DRR099431_2.fastq.gz fastq
...
```

| Type | Files | Data |
| --- | --- | --- |
| `fastq`, `fasta` | one or two | Illumina, single or paired (`fastq` is the default) |
| `bam` | one | Illumina, aligned to this genome |
| `isoseq` | one | PacBio or Nanopore long reads |
| `bam_isoseq` | one | Long reads, aligned |
| `mix` | two short-read files, then one long-read file | Both read types from one sample, assembled together |
| `bam_mix` | short-read BAM, then long-read BAM | The same, aligned |

Libraries from several tissues or conditions help: a transcript found in
fewer than 10% of the libraries is kept only at 100 TPM or more.

## 2. Run

```sh
eviannpy --workdir $RUNS/base -g $DATA/genome.fna -p $DATA/soct.faa -r $DATA/rnaseq.txt -t 8
```

It prints `Running <stage>` for each stage (alignment, assembly, protein
alignment, `merge`, `ab_initio`, `loci`, `pseudo_detect`, `build`) and
finishes in about 45 seconds. The annotation is
`$RUNS/base/genome.fna.pseudo_label.gff`; [section 7](#7-read-the-outputs)
describes it. The [decision flow](../docs/eviann_flow.md) shows what each
stage decides.

**Resume.** Run the same command again. Finished stages print `Reusing
<stage>`; after an interruption the run continues where it stopped, and
after a changed input or option only the affected stages run. The repeat
takes under a second.

**Logs.** `eviannpy.log` in the work directory records the options (including the estimated
maximum intron length), tool versions, every tool command, and tool
messages. `--verbose` prints the commands; `--debug` keeps intermediate
files.

## 3. Long reads

Use an `isoseq` line, or `mix` for short and long reads from one sample.

```sh
eviannpy --workdir $RUNS/isoseq -g $DATA/genome.fna -p $DATA/soct.faa -r $DATA/isoseq.txt -t 8
eviannpy --workdir $RUNS/mix -g $DATA/genome.fna -p $DATA/soct.faa -r $DATA/mix.txt -t 8
```

When long reads yield no single-exon transcript, upstream EviAnn f39cb9b
produces no annotation; eviannpy continues
([upstream findings](../docs/upstream_findings.md)).

## 4. No RNA-seq: related-species transcripts

The transcripts are aligned with minimap2 and treated as one more library.
`-e` can be combined with `-r`.

```sh
eviannpy --workdir $RUNS/related_rna -g $DATA/genome.fna -p $DATA/soct.faa -e $DATA/related_transcripts.fasta -t 8
```

## 5. External CDS models

Each external CDS is compared with the evidence-based coding models:

- **Used as evidence** if its intron chain matches a model or transcript,
  or lies inside one (gffcompare class `=` or `c`).
- **Added as its own gene** if it shares no splice structure with any
  model (classes `u`, `p`, `o`, `x`, `s`).
- **Discarded** if it conflicts, e.g. shares only some introns (`j`, `k`,
  `m`, `n`, ...).

With both `-p` and `-c`, the CDSs replace SNAP and `ab_initio` is skipped.
eviannpy avoids upstream issues
[#6](https://github.com/alekseyzimin/eviann/issues/6) and
[#7](https://github.com/alekseyzimin/eviann/issues/7) here (both fixed
upstream after `f39cb9b`). Without `-p`,
the CDSs are translated and used as the protein evidence, and SNAP runs.

```sh
eviannpy --workdir $RUNS/external -g $DATA/genome.fna -p $DATA/soct.faa -r $DATA/rnaseq.txt \
  -c $DATA/external_cds.gff3 -t 8
eviannpy --workdir $RUNS/cds-only -g $DATA/genome.fna -r $DATA/single_sample.txt -c $DATA/external_cds.gff3 -t 8
```

## 6. Options

```sh
eviannpy --workdir $RUNS/options -g $DATA/genome.fna -p $DATA/soct.faa -r $DATA/rnaseq.txt -t 8 \
  -f -s $DATA/swissprot_subset.fasta --extra $DATA/extra_features.gff3 \
  --partial --lncrnamintpm 40 --mito_contigs $DATA/mito_contigs.txt
```

The command uses the first six options below; the rest are listed for
reference.

| Option | Effect |
| --- | --- |
| `-f` | Align the predicted proteins to Swiss-Prot (BLASTP) and add `Note=Similar to act1: Actin (Schizosaccharomyces pombe ...)` or `Note=function unknown` to each mRNA and FASTA header. Outputs get a `functional_note.` prefix. |
| `-s` | Use this Swiss-Prot FASTA instead of downloading the current release (about 90 MB), for `-f` and the Swiss-Prot fallback. |
| `--extra` | Add genes from another GFF, e.g. tRNAs. Genes overlapping an existing gene on the same strand are skipped. Written to `*.extra.gff`. |
| `--partial` | Keep CDSs with only a start or only a stop codon, for fragmented assemblies. |
| `--lncrnamintpm` | Minimum TPM for lncRNAs (default 0). lncRNAs also need two libraries. |
| `--mito_contigs` | File of contig names that use the mitochondrial stop codons TAA, TAG, AGA, AGG. |
| `-m`, `-d` | Maximum intron length, or the ploidy used to estimate it (default √(genome kb / ploidy × 2) × 1000, at least 100 kb). |
| `--min_prot` | Minimum length in amino acids of ORFs without protein support (default 75). |
| `--tool-dir` | Directory searched before `PATH` for external tools. |

## 7. Read the outputs

| File | Content |
| --- | --- |
| `<genome>.pseudo_label.gff` | The annotation, GFF3 |
| `<genome>.proteins.fasta`, `<genome>.transcripts.fasta` | Protein and spliced transcript sequences |
| `<genome>.functional_note.*`, `*.extra.gff` | The same with `-f` notes or `--extra` features |

Genes are `LOC_00000001`, ... and transcripts `LOC_00000001-mRNA-1`, ...
Coding genes have `mRNA`, `exon`, and `CDS` records; lncRNAs have
`lnc_RNA` and `exon` records.

```text
NC_003421.2  EviAnn  mRNA  60281  60849  .  -  .  ID=LOC_00000002-mRNA-1;Parent=LOC_00000002;evidence_protein_id=XP_013020830.1:uncharacterized_protein_SOCG_04784_[Schizosaccharomyces_octosporus_yFS286];evidence_transcript_id=MSTRG_00000123:1:694.430903;start_codon=ATG;stop_codon=taa;class=k;evidence=complete;num_exons=3;geneID=LOC_00000002;gene_biotype=protein_coding
```

| Attribute | Meaning |
| --- | --- |
| `evidence` | `complete`: transcript with protein support, or a protein alignment that carries the CDS of another protein; `protein_only`: protein alignment with its own CDS and no transcript; `transcript_only`: ORF in a transcript without protein support |
| `evidence_transcript_id` | `MSTRG_<id>:<libraries>:<TPM>`, or the protein alignment for a model built without a transcript |
| `evidence_protein_id` | Supporting protein or external CDS, with its description |
| `class` | gffcompare class of the transcript against the protein: `=` same introns, `k` contains it, `j` shares some introns, `m`/`n` retained intron |
| `start_codon`, `stop_codon` | Codons at the CDS ends; lower case marks soft-masked genome |
| `gene_biotype` | `protein_coding`, `lncRNA`, or `processed_pseudogene` (also `pseudo=true`) |

## 8. Evaluate against a reference

`evaluate.sh` from upstream EviAnn (in the `upstream/eviann` submodule)
scores an annotation against a reference annotation of the same assembly.
Run it inside the run directory; it writes temporary files there.

```sh
curl -o $DATA/refseq.gff.gz \
  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/002/945/GCF_000002945.2_ASM294v3/GCF_000002945.2_ASM294v3_genomic.gff.gz
gunzip $DATA/refseq.gff.gz
cd $RUNS/base
bash $REPO/upstream/eviann/evaluate.sh -r $DATA/refseq.gff -q genome.fna.pseudo_label.gff -g $DATA/genome.fna
```

```text
Transcript Sensitivity: 17.6 Precision: 57.7 F1: 27
CDS Sensitivity: 26.7 Precision: 89.1 F1: 41.1
Gene Sensitivity: 28 Precision: 92.6 F1: 43
Coding Gene Sensitivity: 26.5 Precision: 88.6 F1: 40.8
```

A transcript matches if its intron chain equals a reference transcript's;
a CDS if all its segments are identical; a gene or coding gene if one of
its transcripts or CDSs matches.

All bundled runs:

| Run | Evidence | Time | Transcript F1 | CDS F1 | Gene F1 |
| --- | --- | ---: | ---: | ---: | ---: |
| `base` | 5 subsampled libraries + proteins | 43 s | 27.0 | 41.1 | 43.0 |
| `isoseq` | simulated long reads + proteins | 42 s | 26.7 | 41.3 | 42.8 |
| `mix` | 1 mixed library + proteins | 39 s | 24.8 | 39.7 | 41.2 |
| `related_rna` | *S. octosporus* transcripts + proteins | 50 s | 47.6 | 67.9 | 72.9 |
| `external` | 5 subsampled libraries + proteins + 450 CDSs | 39 s | 29.6 | 44.2 | 47.0 |
| `cds-only` | 1 subsampled library + 450 CDSs | 4 s | 7.5 | 9.0 | 9.3 |
| `options` | `base` + section 6 options | 43 s | 27.2 | 40.7 | 43.1 |

The subsampled reads, 379 simulated long-read genes, a fifth of the
*S. octosporus* transcripts, and 450 CDSs keep most rows low; they show
that each input path works, not how the data types compare. `related_rna`
scores highest because the related transcripts support only 20 models; the
other 4,086 come from protein alignments alone, against 1,097 protein-only
models in `base`. The bundled
96-protein Swiss-Prot subset is too small for the Swiss-Prot fallback,
which stops in `merge`.
