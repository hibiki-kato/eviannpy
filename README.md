# eviannpy

eviannpy is an unofficial Python reimplementation of EviAnn designed to be
easy to read, debug, and extend. It uses upstream EviAnn main at `f39cb9b` as
the baseline and aims for annotation results that are as good or better.
Annotation differences will be evaluated against RefSeq and recorded in
`docs/known_differences.md`. This repository currently contains the package
skeleton.

The original EviAnn was developed by Aleksey V. Zimin, Daniela Puiu, Mihaela
Pertea, James A. Yorke, and Steven L. Salzberg. [EviAnn source](https://github.com/alekseyzimin/eviann)

Zimin et al. (2026), *Efficient evidence-based genome annotation with EviAnn*,
Nature Methods 23, 1521–1527. [Paper](https://doi.org/10.1038/s41592-026-03156-0)

Licensed under the [GNU General Public License v3.0](LICENSE).

See the [toolchain setup](docs/toolchain.md) to create the development
environment and provision the two auxiliary tools.
