# Annotation fixtures

| Directory | Contents |
| --- | --- |
| [spom-small](spom-small/README.md) | Five paired FASTQ libraries, genome, and proteins for the front-half comparison. |
| [spom-checkpoint](spom-checkpoint/README.md) | Merged assemblies, junctions, and protein alignments for the back-half comparisons, plus external CDS evidence. |
| `spom-branches` | RNA manifests, related transcripts, simulated long reads, Swiss-Prot subset, extra features, and a mitochondrial contig list. |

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
