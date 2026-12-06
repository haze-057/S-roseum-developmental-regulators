#!/usr/bin/env bash
set -euo pipefail

QUERY="$1"
OUTPUT="$2"
PROTEOME="$3"
DB="$4"

mkdir -p "$(dirname "$DB")" "$(dirname "$OUTPUT")"

if [[ ! -f "${DB}.pin" || "$PROTEOME" -nt "${DB}.pin" ]]; then
    makeblastdb \
        -in "$PROTEOME" \
        -dbtype prot \
        -out "$DB"
fi

blastp \
    -query "$QUERY" \
    -db "$DB" \
    -evalue 1e-5 \
    -outfmt "6 qseqid sseqid pident length qlen slen qcovhsp evalue bitscore" \
    -out "$OUTPUT"