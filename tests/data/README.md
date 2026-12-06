# Annotation fixtures

| Directory | Contents |
| --- | --- |
| [spom-small](spom-small/README.md) | Five paired FASTQ libraries, genome, and proteins for the front-half comparison. |
| [spom-checkpoint](spom-checkpoint/README.md) | Merged assemblies, junctions, and protein alignments for the back-half comparisons, plus external CDS evidence. |
| `spom-branches` | RNA manifests, related transcripts, simulated long reads, Swiss-Prot subset, extra features, and a mitochondrial contig list. |
| `spom-refseq` | NCBI RefSeq annotation for the S. pombe F1 baseline. |

The related-transcript fixture selects every fifth record starting with the
third of the S. octosporus SO6 transcripts extracted with `gffread -W -w`
from `data/reference/Soct`. The single-sample manifest takes one paired
library from `spom-small`.

The Iso-Seq and mixed-library cases use 2,161 simulated, error-free reads
from 379 spliced S. pombe RefSeq transcripts. A cohort of 217 single-copy
transcripts supplies low-support splice junctions for training. These
fixtures cover the long-read and mixed-input paths only. The Iso-Seq case
assembles the long reads separately from one paired RNA-seq library. The
mix case assembles both input types together.

The 96-protein subset comes from Swiss-Prot release 2026_03 (The UniProt
Consortium, https://www.uniprot.org), licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The functional
case uses a local `wget` mock to supply it, and the missing-evidence case
uses the same mock to exercise upstream's download-failure diagnostic.
Neither case makes a Swiss-Prot network request. The extra-feature model
is synthetic, and the mitochondrial list names S. pombe contig
`NC_088682.1`. [Branch fixture provenance and checksums](spom-branches/manifest.json)

CI derives a paired FASTA and a single-end FASTQ manifest from the paired
short-read fixture. It derives coordinate-sorted BAMs with HISAT2 for
short reads and minimap2 for simulated long reads. The mixed-BAM case
uses the paired BAM and a separately aligned long-read BAM. The `-s`-only
protein fallback uses `soct.faa` so it has enough protein evidence for
TransDecoder.

The RefSeq fixture is the original gzipped NCBI GFF for S. pombe
`GCF_000002945.2` (ASM294v3), annotation release
`GCF_000002945.2-RS_2026_11`, dated 2026-11-13 and retrieved 2026-12-06.
The download matched NCBI's MD5. The harness verifies the SHA-256 of the
bundled gzip before scoring.
[RefSeq provenance and checksums](spom-refseq/manifest.json)
