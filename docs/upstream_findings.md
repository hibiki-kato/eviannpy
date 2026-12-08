# Upstream findings

Examples use S. pombe fixtures with EviAnn main `f39cb9b` as the reference.
Coordinates are 1-based and inclusive. Upstream fixed #6 in `8a105d7` and #7 in `c46cca8`
(2026-12-08); both issues are closed.

| Stage | Upstream source | Observation | Example |
| --- | --- | --- | --- |
| Merge | `src/combine_gene_protein_gff.pl:258–295` (#6) | A single gffcompare hit reaches the coding kernel. An external CDS with class `j`, `m`, or `c` can hide the transcript's protein hit. Fixed upstream in `8a105d7`, which runs a second gffcompare without external CDSs and keeps the external match only for `=` or `k`. | On `NC_003423.3:4285921–4288772(-)`, `MSTRG_00002471:1:29.464241` matches external `MRNA_CLEAN_79` at class `j`. The candidate list also contains `XP_013018430.1:NC_003423.3:4287995` at class `j`, which eviannpy uses for the emitted transcript. |
| Merge | `src/combine_gene_protein_gff.pl:957–969, 1201–1210` (#7) | The used-protein check counts the chosen reference. After choosing an external CDS, upstream can emit the transcript's supporting protein a second time as a protein-only model. At `8a105d7` the extra copies were the `EviAnnP` records from `j_proteins.gtf`. Fixed upstream in `c46cca8` (alekseyzimin/eviann#8), which skips those copies. | `MSTRG_00000370:5:199.154221` uses external `MRNA_CLEAN_55` on `NC_003421.2:730905–733242(-)`. The upstream output includes a protein-only isoform of `XP_013019275.1` at `731472–733221`. eviannpy records that protein as support for the emitted transcript and suppresses the protein-only isoform. |
| Merge | `src/eviann.sh:565–570` | With no single-exon transcript, `grep 'exonCount=1;'` exits 1. With `pipefail` enabled, the failed pipeline stops the `&&` chain before it writes the oriented GTF. | The simulated Iso-Seq-only probe assembled 159 multiexon transcripts, including `STRG.1.1` on `NC_003424.3:126951–129294(-)`, and upstream produced no final annotation. eviannpy continued and emitted 1,302 transcripts. |
| Merge | `src/compute_junction_scores_bed.pl:48–96` | A junction window containing `N` remains in the donor or acceptor variable. The condition also rejects the following records of the opposite type until that variable is replaced. | The seed-zero D. melanogaster background model omits three unambiguous donor windows, including `NT_033779.5:6846873(+)`. Evaluating each window independently preserves the splice cutoff and retained transcript set. |
| Extra features | `src/add_features.pl:30–38` | The assignment `$c=$chrom` should be `$chrom=$c`. Perl aliases `$c` to each element of `@gchr` during `foreach`, so the assignment copies the empty `$chrom` into the array. The later `--extra` loop never checks overlap because its chromosome condition fails immediately. | Upstream imports an extra gene exactly overlapping `NC_003421.2:56927–58435(-)`. eviannpy suppresses that duplicate and imports the matching interval on the opposite strand. |

See [the measured differences](known_differences.md) for the sizes and RefSeq
judgments.
