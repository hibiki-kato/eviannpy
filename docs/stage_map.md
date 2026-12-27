# Stage map for EviAnn fd33f15

Line numbers refer to the [pinned driver](../upstream/eviann/src/eviann.sh).
Module names are relative to `src/eviannpy/`. `G` is the genome FASTA basename,
including its extension, and `P` is the input protein FASTA basename. The
table lists persistent outputs and the intermediate files consumed by later
stages. Upstream removes many intermediates unless `--debug` is enabled.

| Lines | eviannpy entry point | Upstream marker | Reads | Writes |
| --- | --- | --- | --- | --- |
| 1–315 | `cli`, `pipeline`, `driver`, `tools` | None | CLI options, genome, RNA manifest or related-species transcripts, protein and external CDS paths | Genome link in the run directory, optional Swiss-Prot download, max-intron setting |
| 317–414 | `stages.transcripts_assemble` | `transcripts_assemble.success`, with nested `align-build.success` at 405–409 | Genome, RNA manifest, FASTA/FASTQ/BAM reads or related-species transcript FASTA | Optional `G.hst.*` index, `tissue*.bam.sorted.bam`, `tissue*.bam.sorted.bam.gtf`, generated alignment and StringTie scripts |
| 416–482 | `stages.transcripts_merge` | `transcripts_merge.success` | Tissue BAMs and GTFs, genome | `G.junc.bed`, `G.merged.gtf`, transient gffcompare tracking/combined GTF |
| 484–497 | `stages.protein2genome.deduplicate` | `protein2genome.deduplicate.success` | Protein FASTA | `P.uniq` when a protein FASTA is present |
| 499–512 | `stages.protein2genome.align` | `protein2genome.align.success` | Genome, `P.uniq`, max-intron setting | `G.P.uniq.palign.gff`, empty when no protein FASTA was supplied |
| 514–612 | `stages.merge` | `merge.success` at 969 | `G.merged.gtf`, `G.P.uniq.palign.gff` or `-c` CDSs, genome | `G.palign.fixed.gff`, optional `P.cds`, strand-cleaned `G.gtf`, `G.protref.annotated.gtf`, first-pass `G.k.gff`, `G.utrs.gff`, `G.cds.gff` |
| 614–756 | `stages.merge` | Same marker | Genome, `G.k.gff`, `G.gtf`, `G.junc.bed`, `G.protref.annotated.gtf`, `G.utrs.gff`, `G.cds.gff`, `G.palign.fixed.gff` | `G.coding.pwm`, optional `G.neg.pwm`, `G.num_introns.txt`, transcript scores and WAM threshold, `G.spliceFiltered.gtf`, `G.protref.spliceFiltered.annotated.gtf`, second-pass `G.k.gff`, `G.u.gff`, `G.unused_proteins.gff`, `G.abundanceFiltered.spliceFiltered.gtf` |
| 758–855 | `stages.merge` | Same marker | Second-pass models, protein FASTA and `P.uniq`, genome, coding and negative PWMs, intron counts, optional `-c` CDSs | `G.best_unused_proteins.gff`, `G.u.cds.gff`, `G.j_proteins.gtf`, optional `P.all` and updates to the alignments and unused models |
| 857–970 | `stages.merge` | Same marker | `G.palign.fixed.gff`, `G.u.cds.gff`, `G.best_unused_proteins.gff`, `G.j_proteins.gtf`, filtered GTF, genome, coding PWM, proteins and optional mitochondrial contig list | `G.all.combined.gtf`, `G.palign.all.gff`, `G.protref.all.annotated.class.gff`, broken/good CDS FASTAs and reference hits, optional `G.fixed_cds.txt`, final `G.k.gff` and `G.u.gff` |
| 972–1071 | `stages.ab_initio` | `ab_initio.success` | Genome, `G.k.gff`, `G.spliceFiltered.gtf`, fixed/all CDS alignments and final-merge inputs | SNAP training data in `ab_initio/`, `G.spliceFiltered.nomatch.gtf`, `G.snap.combined.gtf`, `G.snap.filtered.gff`, optionally revised `G.k.gff` and `G.u.gff` |
| 1073–1086 | `stages.finalize.loci` | `loci.success` | `G.k.gff`, `G.u.gff` | `G.k.std.gff`, `G.locus_transcripts`, `G.gff` |
| 1088–1137 | `stages.finalize.pseudogenes` | `pseudo_detect.success` | `G.gff`, genome | `G.proteins.fasta` and single-/multi-exon subsets, optional `G.sex2mex.blastp`, `G.pseudo_label.gff` |
| 1139–1141 | `stages.finalize.build` | None | `G.pseudo_label.gff`, genome | Final `G.proteins.fasta` and `G.transcripts.fasta` |
| 1142–1173 | `stages.finalize.functional` (annotation) | `functional.success` when functional annotation is enabled | Pseudogene-labeled GFF and final FASTAs, existing or downloaded Swiss-Prot | `G.maker2uni.blastp`, `G.functional_note.pseudo_label.gff`, `G.functional_note.{proteins,transcripts}.fasta`, summary counters |
| 1175–1194 | `driver` | None | Intermediate files and debug setting | Removes selected intermediates |
| 1196–1214 | `stages.finalize.add_external` | `add_external.success` when `--extra` is supplied | `--extra` GFF and pseudogene-labeled GFF with functional notes when available | `G.pseudo_label.extra.gff` or `G.functional_note.pseudo_label.extra.gff` |

The pin has ten top-level success markers and the nested HISAT2 marker.
The `build` row names the unmarked FASTA export. External CDS evidence
(`-c`) is handled inside `merge`, with separate paths for CDS-only input
(523–533) and CDS plus protein evidence (824–855). The latter sets
`AB_INITIO=0` within that merge execution. Upstream also sets `AB_INITIO=0`
when the maximum intron it derives from the genome size exceeds 500 kb
(311–314), which is 250 Mb at ploidy 2; `-m` avoids this. `add_external` implements the
later `--extra` feature import after optional functional annotation.

For modes that run SNAP, merge publishes its coding and noncoding models
under `.eviannpy/merge-G.k.gff` and `.eviannpy/merge-G.u.gff`. SNAP opens
them under their usual filenames in its own stage directory and publishes
the resulting `G.k.gff` and `G.u.gff` at the run root. This preserves the
files whose checksums are stored in `merge.success`. With protein evidence
and external CDS, or a genome above the size limit, SNAP is skipped and
merge publishes directly at the run root.

## Old port inventory

The reference checkout is `hibiki-kato/eviann-nf-py` at `a32278f`.
**Yes** identifies an output match on the checked input or a byte-identical
helper. **Approximate** identifies useful code that still needs comparison tests
or changes. **Missing** identifies a gap in the old port. The Python port
will use a function only after its comparison tests pass.

| Planned stage | What the old port has | Reuse assessment for f39cb9b |
| --- | --- | --- |
| Driver and preflight | Nextflow workflow and configuration. `gff_ops.py` estimates maximum intron size. | **Missing** standalone CLI, native tool discovery and marker-based resume. The intron-size function is **approximate** pending an input/output comparison. |
| `transcripts_assemble` | `rna_alignment.nf` and nf-core modules for indexing, short/long reads, BAM and mixed assembly. | **Approximate.** Check manifest dispatch, the related-species strand repair and repeat handling at 316–333, tool arguments and filenames. |
| `transcripts_merge` | `MERGE_TISSUE_GTFS`, `JUNCTION_COUNTS` and `pipeline_ops.py` cover single/multi-sample merging and junction counts. | **Approximate.** Verify single-sample naming, the multi-sample support/TPM rule, and junction grouping and ordering against pinned outputs. |
| `protein2genome_deduplicate` | `DEDUPLICATE_PROTEINS` and `gff_ops.py fasta-one`. | **Yes** for the S. pombe protein input. Running both deduplication paths produced identical SHA-256 digests. Check FASTA edge cases before copying. |
| `protein2genome_align` | miniprot nf-core wrapper and Python `convert-miniprot-gff`. | **Approximate.** The old workflow can chunk miniprot input and derive a different command. Check the converter with the pinned flags and the empty-alignment path. |
| `merge` | `combine_*.py`, `pipeline_ops.py`, `splice_sites.py`, `score_transcripts.py`, `check_cds.py`, and Nextflow workflows for ORF detection and repair. `external_cds.nf` prepares `-c` evidence early. | **Approximate.** First, second, and final combine passes have known differences. The old external-CDS flow lacks the pin’s late `externalk`/`externalt`/`externalu` path and current duplicate-CDS suppression. Validate filters, scores, and repair separately before reuse. |
| `ab_initio` | No SNAP workflow. | **Missing.** Port training, masked predictions, `trmap` filtering and conditional recombine from lines 923–1022. |
| `loci` | `REASSIGN_LOCI` and GFF helpers for CDS interval clustering and ID reassignment. | **Approximate.** Verify clustering boundaries, attribute handling, and feature IDs. |
| `pseudo_detect` | `LABEL_PSEUDOGENES_AND_EXPORT_FASTA`, `gff_ops.py` and BLASTP. | **Approximate.** Compare grouped exon IDs, FASTA headers, and the labels and CDS features retained after filtering. |
| `build` | Final `gffread` command in `LABEL_PSEUDOGENES_AND_EXPORT_FASTA`. | **Approximate.** The gffread argument pattern matches. Check both FASTAs with the pinned pseudogene GFF. |
| `functional` | `FUNCTIONAL_ANNOTATION`, Swiss-Prot download and two Perl functional-note helpers. | **Approximate.** Both helpers are byte-identical to the pin. The workflow uses a different download URL and output handling to recheck. |
| Cleanup | Nextflow task work directories and publishing rules. | **Missing.** Port the upstream cleanup and debug-file behavior in the driver. |
| `add_external` | `ADD_EXTRA_FEATURES` invokes `add_features.pl` after functional annotation, when enabled. | **Approximate.** The helper is byte-identical. Verify output naming, marker gating and dependency invalidation. |

## Python replacement milestones

Each replacement compares its outputs with upstream main `f39cb9b` at the
stage boundary and checks the final GFF on the applicable fixtures. Preserve
the accepted #6/#7 behavior. Use the existing RefSeq rules to classify new
annotation differences, fix regressions, and record the evidence in
[`known_differences.md`](known_differences.md). Remove a packaged helper
after its Python replacement passes those checks.

The final integration retains the alignments from `trmap` in each
transcript's candidate list. gffcompare's preferred alignment preserves
the upstream rank when it is eligible. External CDS candidates require
class `=` or `k`. The selected alignment supplies the ORF-repair evidence,
and an emitted RNA model can also consume its supporting protein
alignment. Coding checks work in transcript-oriented coordinates, then
project the resolved CDS back to genomic exons. The same codon logic
handles both strands and the mitochondrial stop set.

| Bundled helper | Milestone | Replacement and verification |
| --- | --- | --- |
| `extract_utr_transcripts.pl` | 4 · CI | Emit UTR transcript groups from the first-pass coding models. Compare both strands and exon boundaries. |
| `detect_readthrough_exons.pl` | 4 · CI | Identify UTR exons covered by the reference CDS. Compare the exon cuts and their owning transcripts. |
| `remove_readthrough_exons.pl` | 4 · CI | Apply the cuts to oriented transcripts. Compare the trimmed models and IDs. |
| `filter_by_class_code.pl` | 4 · CI | Filter match records using the existing class and extent rules. Compare admitted IDs in each merge pass. |
| `filter_by_local_abundance.pl` | 4 · CI | Apply locus abundance rules. Compare the set of retained transcript IDs. |
| `detect_readthroughs.pl` | 4 · CI | Check clustered transcript/CDS spans for readthrough models. Compare the exclusion sets. |
| `add_cds_to_gff.pl` | 4 · CI | Map transcript-oriented TransDecoder CDSs to genomic exons. Compare phase, endpoints, and both strands. |
| `reassign_transcripts.pl` | 4 · CI | Reassign coding loci and parent IDs. Compare gene membership and key attributes. |
| `compute_junction_scores_bed.pl` | 5 · Dmel validation | Count positional 1-, 2-, and 3-mers with NumPy and preserve sparse 7-mer weights. Compare PWM values, rounding, and run time. |
| `score_transcripts_with_hmms.pl` | 5 · Dmel validation | Use NumPy for strand-oriented window extraction and vectorized Markov table lookups. Compare score columns, thresholds, retained transcripts, and wall time. |
| `filter_by_score.pl` | 5 · Dmel validation | Apply the pinned score quantile and terminal averaging in Python. Compare the cutoff, rounding, and filtered GTF. |
| `mask_fasta_file.pl` | 5 · Dmel validation | Mask the complement of the retained intervals using sequence slices. Compare the masked FASTA and SNAP-supported models. |
| `check_cds.pl` | 6 · Integration | Reuse the strand-oriented coordinate and translation routines to partition repair inputs. Compare good and broken CDS sets and the stable TransDecoder inputs. |
| `filter_unused_proteins.pl` | 6 · Integration | Express protein-only eligibility and selection on the CDS candidate model. Compare admitted alignments and final protein-only models. |
| `combine_gene_protein_gff.pl` | 6 · Integration | Port the coding kernel to the candidate list with one strand-oriented start/stop routine and separate selection and suppression. Compare S. pombe and Dmel with and without `-c`, including the accepted #6/#7 changes. |
| `my_maker_functional_gff` | 7 · Distribution | Apply Swiss-Prot notes to GFF models. Compare annotations on a fixed protein and hit fixture. |
| `my_maker_functional_fasta` | 7 · Distribution | Apply the same functional notes to FASTA headers. Compare IDs, note text, and sequence bytes. |
| `add_features.pl` | 7 · Distribution | Import extra gene models with the existing strand-aware overlap rule. Compare admitted features and final GFF. |

## Upstream file mappings for the watcher

The watcher uses the pinned line ranges above for changes to `src/eviann.sh`.
These paths map changed helpers and tool sources to the stages that use them.

| Upstream files | Affected stages |
| --- | --- |
| `src/fix_splice_junctions.pl` | `transcripts_assemble` |
| `src/compute_junction_counts.pl` | `transcripts_merge` |
| `src/ufasta.pl` | `driver`, `transcripts_assemble`, `protein2genome.deduplicate`, `merge`, `pseudo_detect` |
| `src/convert_miniprot_gff.pl`, `miniprot.tgz` | `protein2genome.align` |
| `src/extract_utr_transcripts.pl`, `src/detect_readthrough_exons.pl`, `src/remove_readthrough_exons.pl`, `src/filter_by_class_code.pl`, `src/filter_by_local_abundance.pl`, `src/detect_readthroughs.pl`, `src/filter_by_score.pl`, `src/filter_unused_proteins.pl` | `merge` |
| `src/compute_junction_scores_bed.pl`, `src/score_transcripts_with_hmms.pl` | `merge` |
| `src/check_cds.pl`, `src/add_cds_to_gff.pl`, `TransDecoder-v*.tar.gz` | `merge` |
| `src/combine_gene_protein_gff.pl` | `merge`, `ab_initio` |
| `src/mask_fasta_file.pl`, `snap.tgz` | `ab_initio` |
| `src/reassign_transcripts.pl` | `loci` |
| `src/my_maker_functional_gff`, `src/my_maker_functional_fasta` | `functional` |
| `src/add_features.pl` | `add_external` |
| `stringtie` | `transcripts_assemble` |
| `gffcompare` | `transcripts_merge`, `merge`, `ab_initio` |
| `gffread` | `merge`, `ab_initio`, `loci`, `pseudo_detect`, `build` |
| `trmap` | `merge`, `ab_initio` |
| `samtools`, `samtools-*.tgz` | `transcripts_assemble`, `transcripts_merge` |
| `blastp`, `makeblastdb` | `merge`, `pseudo_detect`, `functional` |
| `evaluate.sh` | Annotation evaluation |
| `Makefile.am`, `configure.ac`, `m4/*` | Toolchain and distribution |
