# Changelog

## Unreleased

- A single-exon model split off a readthrough transcript can now get a CDS.
  Upstream keeps these models but always drops them in the final pass,
  because their GFF source is not one it writes. On the S. pombe checkpoint
  44 models return, and transcript and CDS F1 rise by 0.2-0.3.
- Runs from reads give the same evidence and annotation files whatever the
  thread count. HISAT2 runs with `--reorder --no-temp-splicesite`. Upstream
  lets a read use splice sites found in earlier reads, which depends on the
  threads. StringTie loci are numbered by position, not in the order the
  threads finish. On the full S. pombe reads the F1 scores drop by at most
  0.2. Fewer reads span introns, but 5,079 instead of 5,081 RefSeq introns
  are found.
- Upstream pin moved from `83de07c` to `fd33f15`. The new commit removes a
  branch that external CDSs never reach; eviannpy has no such branch, so its
  output does not change.
- Multi-exon transcripts with the same intron chain have their ends averaged
  only within one contig and strand. Upstream groups them by the chain alone,
  so a transcript could take its ends from another contig and run past the
  end of a short contig. In C. teleta that stopped upstream at the
  pseudogene stage. S. pombe has no such chains, so its output does not change.
- Runs have a RAM limit by default: the memory free at the start (all of it
  on macOS), less 10% of the machine. `--max-ram GB` sets it and
  `--max-ram 0` removes it. It covers the whole run, tools included. The
  kernel enforces it with systemd 253 or later; elsewhere eviannpy checks
  every second.
- miniprot aligns proteins above 10,000 aa in a separate pass on two
  threads, and is retried with half the threads when it runs out of RAM.
  The alignments and their order do not change.
- Upstream pin moved from `44df8e5` to `83de07c`.
  - SNAP is skipped when the maximum intron derived from the genome size
    exceeds 500 kb (genomes above 250 Mb at ploidy 2). Setting `-m` keeps
    SNAP.
  - `evidence=protein_only` now requires the model and its CDS to come from
    the same protein alignment. A protein alignment that carries another
    protein's CDS is `complete`. The set of models does not change.
- Merged transcripts no longer vary between runs on macOS. When samples
  assemble an intron chain with different ends of equal length, the first
  sample's ends are kept, as gffcompare already did on Linux.
- Upstream pin moved from `f39cb9b` to `44df8e5`. The new commits change
  only external CDS integration in `src/eviann.sh` (alekseyzimin/eviann
  #6, #7 and #9), which eviannpy already handles; `evaluate.sh` and the
  F1 baseline are unchanged. Measured differences and `tests/golden/`
  remain records against `f39cb9b`.

## 0.1.0

- Standalone Python annotation pipeline with NumPy splice models and
  external sequence and alignment tools.
- Evidence input, annotation, and export paths from EviAnn main at
  `f39cb9b`, with checksummed checkpoints and atomic stage markers.
- Multiple CDS candidates per transcript for evidence selection and
  suppression of redundant protein-only models.
- Pinned S. pombe comparisons in CI and D. melanogaster checkpoint
  validation against RefSeq.
