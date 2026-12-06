# Changelog

## 0.1.0

- Standalone Python annotation pipeline with NumPy splice models and
  external sequence and alignment tools.
- Evidence input, annotation, and export paths from EviAnn main at
  `f39cb9b`, with checksummed checkpoints and atomic stage markers.
- Multiple CDS candidates per transcript for evidence selection and
  suppression of redundant protein-only models.
- Pinned S. pombe comparisons in CI and D. melanogaster checkpoint
  validation against RefSeq.
