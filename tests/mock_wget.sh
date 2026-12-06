#!/usr/bin/env sh
set -eu

printf '%s\n' "$*" >> "$EVIANN_TEST_WGET_LOG"
if [ "$#" -eq 2 ] && [ "$1" = "--no-check-certificate" ] &&
    [ "$2" = "https://ftp.uniprot.org/pub/databases/uniprot/knowledgebase/complete/uniprot_sprot.fasta.gz" ] &&
    [ -n "$EVIANN_TEST_SWISSPROT" ]; then
    cp "$EVIANN_TEST_SWISSPROT" uniprot_sprot.fasta.gz
else
    exit 1
fi
