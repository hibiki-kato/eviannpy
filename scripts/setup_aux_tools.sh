#!/usr/bin/env bash
set -euo pipefail

if (( $# < 1 || $# > 2 )); then
    printf 'Usage: bash %s TOOL_DIR [EVIANN_2_0_6_ARCHIVE]\n' "$0" >&2
    exit 2
fi

repository=$(cd "$(dirname "$0")/.." && pwd -P)
mkdir -p "$1"
target=$(cd "$1" && pwd -P)
mkdir -p "$target"/{bin,source,transdecoder}

transdecoder="$repository/upstream/eviann/TransDecoder-v5.7.1a.tar.gz"
printf '%s  %s\n' \
    df79a32ba2c76172b8bec93276ea84ca522c007b4c95fcfbd4edad4d395fcbf0 \
    "$transdecoder" | sha256sum --check
tar -xzf "$transdecoder" -C "$target/transdecoder"

release=${2:-$target/EviAnn-2.0.6.tar.gz}
if [[ ! -f $release && $# -eq 1 ]]; then
    curl --fail --location --silent --show-error --retry 3 --output "$release" \
        https://github.com/alekseyzimin/EviAnn_release/releases/download/v2.0.6/EviAnn-2.0.6.tar.gz
fi
printf '%s  %s\n' \
    689c525c6e2989289dfc3e0b7e12c70610c802b45ca0a3330afb4290be1ee8c0 \
    "$release" | sha256sum --check
tar -xzf "$release" -C "$target/source" --strip-components=2 /EviAnn-2.0.6/global-1
(
    cd "$target/source"
    ./configure
    make -C ufasta -j2
    install -m755 ufasta/ufasta "$target/bin/ufasta"
) > "$target/ufasta-build.log" 2>&1 || {
    tail -n 60 "$target/ufasta-build.log" >&2
    exit 1
}
"$target/bin/ufasta" --version
"$target/transdecoder/TransDecoder.LongOrfs" --version
"$target/transdecoder/TransDecoder.Predict" --version
