# S. pombe FASTQ fixture

The ten FASTQ files are a paired subsample of public DDBJ runs DRR099430,
DRR099431, DRR099432, DRR099439, and DRR099440. The selection takes every 128th
pair starting at pair 64 from each library, preserving the original order.
The fixture has 123,701 read pairs. [Read counts and FASTQ checksums](manifest.json)

The FASTA inputs are the S. pombe ASM294v3 genome (`GCF_000002945.2`) and
the S. octosporus protein evidence used for the milestone 3 full-read run.
Their uncompressed SHA-256 values are:

| File | SHA-256 |
| --- | --- |
| `genome.fna` | `fc3a90996a09d653880aea616e235c878a3224eb678f9d5f099b9d4821b29762` |
| `soct.faa` | `4e2cf436b97e43ec1d816ca17cbb447a58f17d31cd4591e543c45208ca440696` |

Unpack the two FASTA files into a scratch directory. The FASTQ paths in
`rnaseq.txt` resolve relative to the manifest. Pass that manifest to
`eviannpy -r`. For upstream EviAnn, resolve the FASTQ paths to absolute
paths before invoking its driver from a separate run directory.
