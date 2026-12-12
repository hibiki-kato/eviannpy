# Changelog

## Unreleased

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
