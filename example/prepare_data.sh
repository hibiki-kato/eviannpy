#!/bin/bash
# Stage the bundled S. pombe test data for the tutorial.
# Usage: bash example/prepare_data.sh DIRECTORY
set -euo pipefail

[ $# -eq 1 ] || { echo "Usage: $0 DIRECTORY" >&2; exit 1; }
data="$(cd "$(dirname "$0")/../tests/data" && pwd)"
mkdir -p "$1"
out="$(cd "$1" && pwd)"

# RNA manifests: rewrite read paths relative to the manifest as absolute paths.
manifest() {
  local dir; dir="$(cd "$(dirname "$1")" && pwd)"
  awk -v dir="$dir" '{for (i = 1; i < NF; i++) if ($i !~ /^\//) $i = dir "/" $i; print}' "$1" > "$2"
}

gunzip -c "$data/spom-small/genome.fna.gz" > "$out/genome.fna"
gunzip -c "$data/spom-small/soct.faa.gz" > "$out/soct.faa"
manifest "$data/spom-small/rnaseq.txt" "$out/rnaseq.txt"
for name in single_sample isoseq mix; do
  manifest "$data/spom-branches/$name.txt" "$out/$name.txt"
done
gunzip -c "$data/spom-branches/related_transcripts.fasta.gz" > "$out/related_transcripts.fasta"
gunzip -c "$data/spom-branches/swissprot_subset.fasta.gz" > "$out/swissprot_subset.fasta"
cp "$data/spom-branches/extra_features.gff3" "$data/spom-branches/mito_contigs.txt" "$out/"
gunzip -c "$data/spom-checkpoint/external_cds.gff3.gz" > "$out/external_cds.gff3"

echo "Tutorial data is ready in $out"
