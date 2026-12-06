#!/usr/bin/env bash
set -euo pipefail

"$PYTHON" -m pip install --no-deps --no-build-isolation .
(
    cd ufasta-source/global-1
    ./configure --prefix="$PREFIX"
    make -C ufasta -j "${CPU_COUNT:-1}"
    install -m755 ufasta/ufasta "$PREFIX/bin/ufasta"
)

transdecoder="$PREFIX/libexec/eviannpy/transdecoder"
mkdir -p "$transdecoder"
cp -R transdecoder/PerlLib transdecoder/util transdecoder/TransDecoder.* "$transdecoder/"
for tool in TransDecoder.LongOrfs TransDecoder.Predict; do
    ln -s "../libexec/eviannpy/transdecoder/$tool" "$PREFIX/bin/$tool"
done
