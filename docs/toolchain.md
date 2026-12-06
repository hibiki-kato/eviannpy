# Toolchain

From the repository root, initialize the reference submodule and create the
dedicated environment. The ten tool package versions in
[`environment.yml`](../environment.yml) match the desktop EviAnn reference.
`gffcompare` also provides `trmap`, and SNAP provides `fathom`, `forge`,
`gff3_to_zff.pl`, and `hmm-assembler.pl`.

```sh
git submodule update --init
conda create --file environment.yml --strict-channel-priority --yes
conda activate eviannpy
python -m pip install -e .
```

The package source lives in `src/eviannpy/`. Run `python -m pytest` from
the repository root after installation. The test suite imports the installed
package, including when a built wheel is installed for CI.

## TransDecoder and ufasta

Provision these tools in an external cache with GNU tar, GNU Make, a C++
compiler, and curl. TransDecoder comes from the pinned EviAnn Git tree. The
compiled `ufasta` source comes from the checksummed EviAnn 2.0.6 distribution
archive used by the desktop reference package. Build the `ufasta` target
directly. [EviAnn 2.0.6 source distribution](https://github.com/alekseyzimin/EviAnn_release/releases/tag/v2.0.6)

```bash
(
    set -euo pipefail
    tools="${XDG_CACHE_HOME:-$HOME/.cache}/eviannpy/setup"
    mkdir -p "$tools"/{bin,source,transdecoder}

    printf '%s  %s\n' \
        df79a32ba2c76172b8bec93276ea84ca522c007b4c95fcfbd4edad4d395fcbf0 \
        upstream/eviann/TransDecoder-v5.7.1a.tar.gz | sha256sum --check
    tar -xzf upstream/eviann/TransDecoder-v5.7.1a.tar.gz -C "$tools/transdecoder"

    release="$tools/EviAnn-2.0.6.tar.gz"
    curl --fail --location --output "$release" \
        https://github.com/alekseyzimin/EviAnn_release/releases/download/v2.0.6/EviAnn-2.0.6.tar.gz
    printf '%s  %s\n' \
        689c525c6e2989289dfc3e0b7e12c70610c802b45ca0a3330afb4290be1ee8c0 \
        "$release" | sha256sum --check
    tar -xzf "$release" -C "$tools/source" --strip-components=2 /EviAnn-2.0.6/global-1
    cd "$tools/source"
    ./configure
    make -C ufasta -j2
    install -m755 ufasta/ufasta "$tools/bin/ufasta"
)

tools="${XDG_CACHE_HOME:-$HOME/.cache}/eviannpy/setup"
export PATH="$tools/bin:$tools/transdecoder:$PATH"
ufasta --version
TransDecoder.LongOrfs --version
TransDecoder.Predict --version
```

The patched archive and the stock TransDecoder 5.7.1 archive differ in three
files. `PerlLib/Gene_obj.pm` always uses the quoted-name branch (which
preserves existing quotes), `PerlLib/GFF3_utils2.pm` keeps percent escapes in GFF3
attributes, and `util/uri_unescape.pl` passes each line through. Together
these changes remove the `URI::Escape` dependency and change the handling
of escaped attributes. Both commands report 5.7.1, so the checksum identifies
the patched distribution. [Upstream patch](https://github.com/alekseyzimin/eviann/commit/036cf22)

The pinned upstream tree also supplies `src/ufasta.pl`. Its `extract` command
strips description text from FASTA headers, while the compiled binary retains
it. The build above matches the desktop reference on `one`, `sizes -H`,
`n50 -S`, and `extract -f` on a test FASTA containing description text.
