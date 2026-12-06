#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

RESULTS_DIR="$BASE_DIR/results"
DB="$BASE_DIR/data/blast_db/neighborhoods_db"
if [[ $# -eq 1 && "$1" == "--bldc" ]]; then
    RESULTS_DIR="$RESULTS_DIR/bldc"
    DB="$RESULTS_DIR/blast_db/neighborhoods_db"
elif [[ $# -eq 1 && "$1" == "--bldc-seven" ]]; then
    RESULTS_DIR="$RESULTS_DIR/bldc_seven"
    DB="$RESULTS_DIR/blast_db/neighborhoods_db"
elif [[ $# -eq 1 && "$1" == "--roseum-subroseum" ]]; then
    RESULTS_DIR="$RESULTS_DIR/roseum_subroseum"
    DB="$RESULTS_DIR/blast_db/neighborhoods_db"
elif [[ $# -ne 0 ]]; then
    echo "Usage: bash $0 [--bldc | --bldc-seven | --roseum-subroseum]" >&2
    exit 2
fi

INPUT="$RESULTS_DIR/neighborhoods.faa"
OUTPUT="$RESULTS_DIR/neighborhood_hits.tsv"

mkdir -p "$(dirname "$DB")" "$(dirname "$OUTPUT")"

makeblastdb \
    -in "$INPUT" \
    -dbtype prot \
    -parse_seqids \
    -out "$DB"

blastp \
    -query "$INPUT" \
    -db "$DB" \
    -evalue 1e-5 \
    -outfmt "6 qseqid sseqid pident length qlen slen evalue bitscore qstart qend sstart send" \
    -out "$OUTPUT"

echo "BLASTP completed: $OUTPUT"
