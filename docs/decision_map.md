# Biological decision-to-code map

Every node ID in the [current eviannpy flowchart](eviann_flow.md) is mapped below to the Python function that
implements it. Multiple boxes can describe decisions inside one function; a box can also span several functions.
Links point to the relevant definitions. Diagram subgraph IDs group biological stages rather than executable code.
Memory caps, scheduling and resume controls are not flowchart nodes. See the [stage map](stage_map.md) for
execution boundaries and SNAP eligibility.

## Inputs and evidence preparation

| IDs | Biological operation | Implementation |
| --- | --- | --- |
| G, R, P, E, X | Genome, RNA, protein, related-transcript and external-CDS inputs | [`cli.parser`](../src/eviannpy/cli.py#L13) |
| DM, MI0, MI | Maximum intron length: supplied or estimated from genome size/ploidy | [`pipeline._max_intron`](../src/eviannpy/pipeline.py#L62) |
| DMT, MT | Mitochondrial stop-codon set | [`integrate.combine.combine`](../src/eviannpy/integrate/combine.py#L179); [`integrate.coding.stops_for`](../src/eviannpy/integrate/coding.py#L35) |
| DE, DE0, E1, E2 | Related-transcript alignment, splice correction, assembly and evidence weighting | [`stages.transcripts_assemble.run`](../src/eviannpy/stages/transcripts_assemble.py#L36); [`stages.transcripts_assemble._related_transcripts`](../src/eviannpy/stages/transcripts_assemble.py#L149); [`stages.transcripts_assemble._repair_related`](../src/eviannpy/stages/transcripts_assemble.py#L194) |
| DR, DR0, RT | Dispatch RNA libraries or use related-species transcript evidence | [`pipeline.annotate`](../src/eviannpy/pipeline.py#L89); [`stages.transcripts_assemble.run`](../src/eviannpy/stages/transcripts_assemble.py#L36) |
| H | Short-read spliced alignment | [`stages.transcripts_assemble._short_alignments`](../src/eviannpy/stages/transcripts_assemble.py#L66) |
| LR | Long-read spliced alignment | [`stages.transcripts_assemble._long_alignments`](../src/eviannpy/stages/transcripts_assemble.py#L142) |
| ST, STL, STM | StringTie short/long/mixed assembly and expression filtering | [`stages.transcripts_assemble.run`](../src/eviannpy/stages/transcripts_assemble.py#L36); [`stages.transcripts_assemble._expressed`](../src/eviannpy/stages/transcripts_assemble.py#L92) |
| J | Count and strand RNA splice junctions | [`stages.transcripts_merge.run`](../src/eviannpy/stages/transcripts_merge.py#L19); [`stages.transcripts_merge._junction_counts`](../src/eviannpy/stages/transcripts_merge.py#L73); [`stages.transcripts_merge._strand`](../src/eviannpy/stages/transcripts_merge.py#L89) |
| NS, ONE, MG | Merge samples, choose transcript ends and filter by sample support/TPM | [`stages.transcripts_merge.run`](../src/eviannpy/stages/transcripts_merge.py#L19); [`stages.transcripts_merge._settle_ties`](../src/eviannpy/stages/transcripts_merge.py#L47); [`stages.transcripts_merge._name_transcripts`](../src/eviannpy/stages/transcripts_merge.py#L117) |
| DP, DC, DSF, SPU, SPD | Choose supplied proteins, external-CDS-only evidence or Swiss-Prot | [`pipeline._evidence_mode`](../src/eviannpy/pipeline.py#L74); [`pipeline.annotate`](../src/eviannpy/pipeline.py#L89); [`stages.finalize.swissprot_reference`](../src/eviannpy/stages/finalize.py#L20) |
| PD | Deduplicate identical proteins | [`stages.protein2genome.deduplicate`](../src/eviannpy/stages/protein2genome.py#L23) |
| PM | Align proteins to the genome and convert alignments | [`stages.protein2genome.align`](../src/eviannpy/stages/protein2genome.py#L41); [`stages.protein2genome._miniprot`](../src/eviannpy/stages/protein2genome.py#L71); [`stages.protein2genome._convert`](../src/eviannpy/stages/protein2genome.py#L98) |
| XONLY | Use external CDSs in place of protein alignments when no proteins are supplied | [`stages.merge.run`](../src/eviannpy/stages/merge.py#L33); [`stages.merge._external_alignments`](../src/eviannpy/stages/merge.py#L220) |

## Transcript filtering and CDS candidates

| IDs | Biological operation | Implementation |
| --- | --- | --- |
| O1, O2 | Repair strands and remove conflicting single-exon transcripts | [`stages.splice_filter.prepare_transcripts`](../src/eviannpy/stages/splice_filter.py#L35) |
| C1, CB1, CB2 | Protein matching and successive CDS combination passes | [`stages.merge.run`](../src/eviannpy/stages/merge.py#L33); [`stages.common.compare`](../src/eviannpy/stages/common.py#L53); [`integrate.combine.combine`](../src/eviannpy/integrate/combine.py#L179) |
| SP | Train positive/negative splice-site models | [`stages.splice_filter.train_splice_models`](../src/eviannpy/stages/splice_filter.py#L113); [`stages.splice_models.train`](../src/eviannpy/stages/splice_models.py#L54) |
| SS | Score transcript splice sites | [`stages.splice_models.score`](../src/eviannpy/stages/splice_models.py#L176) |
| TH, SF | Set the splice-score threshold, filter transcripts and average ends | [`stages.splice_models.filter_transcripts`](../src/eviannpy/stages/splice_models.py#L209); [`stages.splice_filter.splice_filter`](../src/eviannpy/stages/splice_filter.py#L164) |
| RTX | Find and trim readthrough UTR exons; keep a part that matches another protein as a transcript | [`stages.splice_filter._split_off_models`](../src/eviannpy/stages/splice_filter.py#L196); [`stages.readthrough.detect_exons`](../src/eviannpy/stages/readthrough.py#L32); [`stages.readthrough.remove_exons`](../src/eviannpy/stages/readthrough.py#L52) |
| LA | Filter abundance within each locus and protein match | [`stages.annotation_filters.filter_by_abundance`](../src/eviannpy/stages/annotation_filters.py#L39) |
| RD | Remove readthrough transcripts | [`stages.merge._remove_readthroughs`](../src/eviannpy/stages/merge.py#L136); [`stages.readthrough.detect_models`](../src/eviannpy/stages/readthrough.py#L86) |
| UP, UP1 | Score/filter unused proteins and remove readthroughs | [`stages.merge._protein_only_models`](../src/eviannpy/stages/merge.py#L160) |
| UP2, UP3, BUP | Select protein-only candidates using valid ends, score floors and near ties | [`integrate.protein_only.filter_proteins`](../src/eviannpy/integrate/protein_only.py#L36) |
| UT, TD, UCDS | Predict and project transcript-derived ORFs with protein homology support | [`stages.orfs.transcript_only_cds`](../src/eviannpy/stages/orfs.py#L34); [`stages.orfs._predict`](../src/eviannpy/stages/orfs.py#L13); [`stages.orfs.project_cds`](../src/eviannpy/stages/orfs.py#L64) |
| JP | Add class-j protein alignments as transcript candidates | [`stages.merge._junction_proteins`](../src/eviannpy/stages/merge.py#L209) |
| XC, XCN, XC1, XC2, XC3, XC4, XC5 | Admit external CDSs and remove overlapping transcript-derived CDSs | [`stages.merge.run`](../src/eviannpy/stages/merge.py#L33); [`stages.merge._add_external_cds`](../src/eviannpy/stages/merge.py#L258); [`stages.merge._external_alignments`](../src/eviannpy/stages/merge.py#L220) |
| ALL, CDSALL | Assemble transcript and CDS candidate sets | [`stages.merge.run`](../src/eviannpy/stages/merge.py#L33) |
| C2 | Best CDS matches with/without externals and full trmap candidate pools | [`stages.merge._select_with_external_cds`](../src/eviannpy/stages/merge.py#L105); [`integrate.candidates.read_candidates`](../src/eviannpy/integrate/candidates.py#L165) |
| C2S | Apply ordered CDS-selection rules and record consumed proteins | [`integrate.candidates.apply_candidates`](../src/eviannpy/integrate/candidates.py#L199); [`integrate.candidates.select`](../src/eviannpy/integrate/candidates.py#L146); [`integrate.candidates.consumed_proteins`](../src/eviannpy/integrate/candidates.py#L125) |
| CF, DROP0 | Reject implausible CDS matches by class and extent | [`stages.annotation_filters.filter_by_class`](../src/eviannpy/stages/annotation_filters.py#L12) |
| BR | Partition broken CDSs, predict replacement frames and retain homology-supported repair | [`integrate.repair.partition`](../src/eviannpy/integrate/repair.py#L39); [`stages.orfs.repair_broken_cds`](../src/eviannpy/stages/orfs.py#L100) |

## Final CDS decisions and annotation

| IDs | Biological operation | Implementation |
| --- | --- | --- |
| F0, NC | Separate coding from noncoding models by selected match | [`integrate.annotations.annotated_models`](../src/eviannpy/integrate/annotations.py#L117); [`integrate.combine.combine`](../src/eviannpy/integrate/combine.py#L179) |
| F1, DROP1 | Remove contained models except accepted external/protein exceptions | [`integrate.selection.is_redundant`](../src/eviannpy/integrate/selection.py#L82) |
| F2, F2X | Place CDS; preserve external model CDS without ordinary end/frame refinement | [`integrate.combine.combine`](../src/eviannpy/integrate/combine.py#L179); [`integrate.placement.resolve_cds`](../src/eviannpy/integrate/placement.py#L50) |
| F3, F3a, F4, F5 | Frame trimming, premature stops and terminal codon search/extension | [`integrate.placement.resolve_cds`](../src/eviannpy/integrate/placement.py#L50); [`integrate.coding.CodonPositions`](../src/eviannpy/integrate/coding.py#L108); [`integrate.coding.extend_cds`](../src/eviannpy/integrate/coding.py#L180) |
| F6, DROP4, F7, DROP2, F8, DROP3 | Require CDS length, valid ends and weak-match coverage | [`integrate.placement.resolve_cds`](../src/eviannpy/integrate/placement.py#L50) |
| F9 | Order models and suppress already-used references or duplicate CDS chains | [`integrate.selection.select_coding_genes`](../src/eviannpy/integrate/selection.py#L95) |
| F10 | Track used references; retire protein-only copies consumed by emitted external-CDS transcripts | [`integrate.candidates.consumed_proteins`](../src/eviannpy/integrate/candidates.py#L125); [`integrate.selection.select_coding_genes`](../src/eviannpy/integrate/selection.py#L95); [`integrate.selection.drop_consumed_protein_models`](../src/eviannpy/integrate/selection.py#L132) |
| EV | Assign protein_only, transcript_only or complete evidence labels | [`integrate.selection.CodingModel`](../src/eviannpy/integrate/selection.py#L36) |
| F12, F13 | Filter noncoding loci by coding overlap, junction agreement, TPM and sample support | [`integrate.combine._noncoding_records`](../src/eviannpy/integrate/combine.py#L122) |
| DAB, AB1, AB2, AB3, DAB2, AB4 | Optional SNAP training, masked prediction, support filtering and recombination | [`stages.ab_initio.run`](../src/eviannpy/stages/ab_initio.py#L19); [`stages.ab_initio._training_rows`](../src/eviannpy/stages/ab_initio.py#L73); [`stages.ab_initio._predict_strands`](../src/eviannpy/stages/ab_initio.py#L105); [`stages.ab_initio._snap_matches`](../src/eviannpy/stages/ab_initio.py#L141) |
| L1 | Group coding transcripts by CDS overlap and assign genes | [`stages.finalize.loci`](../src/eviannpy/stages/finalize.py#L42); [`stages.finalize.reassign_loci`](../src/eviannpy/stages/finalize.py#L77) |
| PS1, PS1a, PS2 | Detect processed pseudogenes and remove their CDS features | [`stages.finalize.pseudogenes`](../src/eviannpy/stages/finalize.py#L140); [`stages.finalize._label_pseudogenes`](../src/eviannpy/stages/finalize.py#L174) |
| DF, FN1 | Assign product names from Swiss-Prot homology | [`stages.finalize.functional`](../src/eviannpy/stages/finalize.py#L198) |
| DX, FN2 | Import nonoverlapping extra gene models | [`stages.finalize.add_external`](../src/eviannpy/stages/finalize.py#L210); [`stages.functional_notes.add_features`](../src/eviannpy/stages/functional_notes.py#L92) |
| OUT | Export the final annotation and protein/transcript sequences | [`stages.finalize.build`](../src/eviannpy/stages/finalize.py#L192); [`stages.finalize.functional`](../src/eviannpy/stages/finalize.py#L198); [`stages.finalize.add_external`](../src/eviannpy/stages/finalize.py#L210) |

## Ordered CDS-selection rules (C2S)

| IDs | Biological operation | Implementation |
| --- | --- | --- |
| CS1 | Keep a nonexternal best match | [`integrate.candidates.keep_evidence_match`](../src/eviannpy/integrate/candidates.py#L77) |
| CS2 | Keep an accepted external best match | [`integrate.candidates.keep_accepted_external`](../src/eviannpy/integrate/candidates.py#L82) |
| CS3 | Find another accepted external CDS | [`integrate.candidates.other_accepted_external`](../src/eviannpy/integrate/candidates.py#L87) |
| CS4 | Fall back to the coding match without externals | [`integrate.candidates.protein_match_without_externals`](../src/eviannpy/integrate/candidates.py#L96) |
| CS5 | Find another coding nonexternal candidate | [`integrate.candidates.best_evidence_candidate`](../src/eviannpy/integrate/candidates.py#L101) |
| CS6 | Retain the noncoding result without externals | [`integrate.candidates.no_coding_match`](../src/eviannpy/integrate/candidates.py#L110) |

The order is defined by `SELECTION_RULES` in [candidates.py](../src/eviannpy/integrate/candidates.py).
`consumed_proteins` records protein support; `drop_consumed_protein_models` removes copies only when
an RNA transcript carrying the external CDS is written. External inputs are tagged `EviAnnE`
(`ModelSource.EXTERNAL`) by `_external_alignments`; `annotated_models` uses their selected `cmp_ref` without a special self-reference override.

## Rule constants and parameters

[heuristics.py](../src/eviannpy/heuristics.py) defines the shared biological constants:

| IDs | Constants |
| --- | --- |
| LA | `ABUNDANCE_CLASS_FACTOR`, `ABUNDANCE_DEFAULT_FACTOR`, `ABUNDANCE_EXPONENT`, `ABUNDANCE_EXPONENT_NO_PROTEIN` |
| UP2, UP3 | `PROTEIN_END_SEARCH`, `PROTEIN_SCORE_MARGIN`, `PROTEIN_FLOOR_CAP`, `PROTEIN_TIE_RATIO`, `PROTEIN_TIE_WIDENING` |
| C2S, CS2, CS3 | `EXTERNAL_ACCEPTED_CLASSES` |
| CF | `PARTIAL_MATCH_FLANK`, `NONCODING_CLASSES` |
| F0, F9 | `CODING_CLASSES`, `NONCODING_CLASSES` |
| BR, F5–F8 | `TERMINAL_FLANK`, `MIN_ALIGNMENT_FRACTION`, `STRONG_MATCH_CLASSES` |
| F13 | `LNC_JUNCTION_DIVERSITY_MAX`, `LNC_MIN_SAMPLES` |

Other biological parameters are local to the linked functions: splice-model orders and score thresholds (SP/TH),
readthrough locus size (RD), protein alignment parameters (PM), and TransDecoder/BLAST settings (TD/BR).
The minimum ORF length, partial-CDS setting and lncRNA TPM minimum come from `cli.parser`.

## Changing a biological rule

- Change its implementation or constant and update the corresponding flowchart box and mapping row together.
- To change CDS preference, edit `SELECTION_RULES`; `select` also accepts a replacement rule tuple for experiments.
- To change CDS validity, edit the appropriate F2–F8 check in `resolve_cds`.
- Keep execution controls in the operational documentation, outside the biological flowchart.
