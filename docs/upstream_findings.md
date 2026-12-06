# Upstream findings

Examples use the S. pombe checkpoint and external CDS fixture from milestone
2, with EviAnn main `f39cb9b` as the reference. Coordinates are 1-based and
inclusive.

| Stage | Upstream source | Observation | Example |
| --- | --- | --- | --- |
| Merge | `src/combine_gene_protein_gff.pl:258–295` (#6) | A single gffcompare hit reaches the coding kernel. An external CDS with class `j`, `m`, or `c` can hide the transcript's protein hit. | On `NC_003423.3:4285921–4288772(-)`, `MSTRG_00002471:1:29.464241` matches external `MRNA_CLEAN_79` at class `j`. The candidate list also contains `XP_013018430.1:NC_003423.3:4287995` at class `j`, which eviannpy uses for the emitted transcript. |
| Merge | `src/combine_gene_protein_gff.pl:957–969, 1201–1210` (#7) | The used-protein check counts the chosen reference. After choosing an external CDS, upstream can emit the transcript's supporting protein a second time as a protein-only model. | `MSTRG_00000370:5:199.154221` uses external `MRNA_CLEAN_55` on `NC_003421.2:730905–733242(-)`. The upstream output includes a protein-only isoform of `XP_013019275.1` at `731472–733221`. eviannpy records that protein as support for the emitted transcript and suppresses the protein-only isoform. |

See [the measured differences](known_differences.md) for the sizes and RefSeq
judgments.
