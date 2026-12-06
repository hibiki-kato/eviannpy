# Toolchain

Every external tool comes from conda-forge and bioconda through
[`environment.yml`](../environment.yml). Nothing is compiled or downloaded
outside conda. The tools that decide the annotation are pinned: HISAT2,
StringTie, miniprot, minimap2, BLAST, SNAP, TransDecoder, gffread, and
gffcompare. samtools, coreutils, Perl, and wget only convert, sort, or
download data, so conda picks a version that fits each platform. The
weekly CI run would show if one of them changed a score.

```sh
git submodule update --init
conda create --file environment.yml --strict-channel-priority --yes
conda activate eviannpy
python -m pip install -e .
```

`gffcompare` also provides `trmap`, and SNAP provides `fathom`, `forge`,
`gff3_to_zff.pl`, and `hmm-assembler.pl`. The package source lives in
`src/eviannpy/`. Run `python -m pytest` from the repository root after
installation. The submodule holds upstream EviAnn, used for its
`evaluate.sh` and for the reference comparisons; eviannpy does not run
code from it.

## Differences from upstream's bundled tools

Upstream EviAnn ships some tools inside its repository. eviannpy uses
conda packages or Python instead.

| Upstream | eviannpy | Effect |
| --- | --- | --- |
| TransDecoder 5.7.1a, patched to drop the Perl `URI::Escape` dependency ([036cf22](https://github.com/alekseyzimin/eviann/commit/036cf22)) | bioconda `transdecoder` 5.7.1, with `perl-uri` | The patch only changes names that contain `%XX` escapes. The CI scenarios give the same annotation with either. |
| Compiled `ufasta` (`one`, `sizes -H`, `n50 -S`, `extract -f`) | `eviannpy.io.fasta` | Same output byte for byte; also accepts a file whose last line has no newline |
| System `sort` | GNU `sort` from conda-forge `coreutils`, run with `LC_ALL=C` | The same order on Linux and macOS and in any locale |
