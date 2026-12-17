# Decision map

Where each box of the [decision flow](eviann_flow.md) lives in eviannpy, for the merge stage and the final
combine. Box IDs are the Mermaid node IDs in `eviann_flow.md`. Module names are relative to `src/eviannpy/`.
Constants are in [`heuristics.py`](../src/eviannpy/heuristics.py). [Stage map](stage_map.md) covers the other
stages by upstream line range.

| Box | Decision | Function | Constants |
| --- | --- | --- | --- |
| O1, O2 | Fix strands, drop single-exon transcripts inside multi-exon ones | `stages.splice_filter.prepare_transcripts` | |
| C1, CB1 | Best protein per transcript, first combine | `stages.merge.run`, `integrate.combine.combine` | |
| SP, SS, TH, SF | Splice models, transcript scores, threshold, filter | `stages.splice_filter`, `stages.splice_models` | |
| RTX | Trim readthrough exons | `stages.readthrough.detect_exons`, `remove_exons` | |
| LA | Local abundance filter | `stages.annotation_filters.filter_by_abundance` | `ABUNDANCE_*` |
| RD | Readthrough transcripts | `stages.merge._remove_readthroughs`, `stages.readthrough.detect_models` | |
| UP1 | Unused proteins: splice threshold, readthroughs | `stages.merge._unused_proteins` | |
| UP2, UP3 | Protein-only candidates: ends, score floor, near ties | `integrate.protein_only.filter_proteins` | `PROTEIN_*` |
| UT, TD | ORF-derived CDSs for transcripts without a protein | `stages.orfs.transcript_only_cds` | |
| JP | `j` proteins become candidates (`EviAnnP`) | `stages.merge._junction_proteins` | |
| XC1–XC4 | External CDSs as candidates | `stages.merge._merge_external` | |
| CF | Is the match believable? | `stages.annotation_filters.filter_by_class` | `PARTIAL_MATCH_FLANK` |
| BR | Broken ORF repair | `stages.orfs.repair_broken_cds`, `integrate.repair.partition` | `MIN_ALIGNMENT_FRACTION` |
| C2, F0 | Which CDS a transcript carries (with external CDSs) | `integrate.candidates.select`, via `stages.merge._select_with_external_cds` | `EXTERNAL_ACCEPTED_CLASSES` |
| F1 | Contained models are redundant | `integrate.annotations.annotated_models` | |
| F2–F8 | Place the CDS, frame, stops, ends, length, weak matches | `integrate.combine.resolve_cds` | `TERMINAL_FLANK`, `MIN_ALIGNMENT_FRACTION`, `STRONG_MATCH_CLASSES` |
| F9, F10 | Output order per locus, used proteins, repeated chains | `integrate.combine._coding_records` | `CODING_CLASSES` |
| F10 | Proteins consumed by a transcript with an external CDS | `integrate.candidates.consumed_proteins`, `integrate.combine._retire_consumed_protein_only_models` | |
| DAB | Skip SNAP for large genomes | `cli._genome_allows_snap` | `SNAP_MAX_DERIVED_INTRON` |
| F12, F13 | lncRNA loci | `integrate.combine._noncoding_records` | `LNC_JUNCTION_DIVERSITY_MAX`, `LNC_MIN_SAMPLES` |

## Where eviannpy departs from the flow

Upstream f39cb9b gives each transcript only the one CDS reference gffcompare picks (C2). With external CDSs,
eviannpy keeps every trmap candidate and chooses with an ordered rule list, `SELECTION_RULES` in
`integrate/candidates.py`:

1. A match to a protein, transcript ORF or SNAP model is kept.
2. An external CDS that matches with `=` or `k` is kept.
3. Otherwise another external CDS on the transcript that matches with `=` or `k`.
4. Otherwise the match without external CDSs (a second gffcompare), when it is coding. This is upstream's fix for
   #6 in `8a105d7`.
5. Otherwise the best other coding candidate that is not external.
6. Otherwise the non-coding result without external CDSs.

A transcript that keeps an external CDS consumes its protein match without externals and every protein with the
same CDS chain. Their protein-only models are not emitted (#7; upstream `c46cca8` drops the `EviAnnP` copies).

## Changing a rule

- A number or class set: edit its constant in `heuristics.py`, which names the box it belongs to.
- How a transcript's CDS is chosen: add, remove or reorder functions in `SELECTION_RULES`. Each rule takes the
  transcript (with its candidates), its best match and its best match without external CDSs, and returns a
  `Match` or None. `select` accepts another rule tuple, so a variant can be tested without editing the default.
- A new check on a placed CDS: add it to `resolve_cds` at the step it belongs to; the steps are marked F2–F8.
- Update the box in `eviann_flow.md` and its row here in the same change.

Not yet in `heuristics.py`: the splice score bonuses and threshold (TH), TransDecoder and BLAST parameters (TD),
and the readthrough locus size (RD). The lncRNA TPM minimum is a command-line option.
