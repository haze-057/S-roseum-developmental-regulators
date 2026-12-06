#!/usr/bin/env bash
set -euo pipefail

# Project root
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Directories
QUERY_DIR="$BASE_DIR/data/reference_proteins"
DB="$BASE_DIR/data/blast_db/comparative_proteins"
OUTPUT_DIR="$BASE_DIR/results/developmental_regulators"

# Local proteomes to include in the BLAST database.
PROTEOMES=(
    "$BASE_DIR/data/A_missouriensis/GCF_000284295.1_ASM28429v1_protein.faa"
    "$BASE_DIR/data/F_alni/GCF_000058485.1_ASM5848v1_protein.faa"
    "$BASE_DIR/data/S_coelicolor/GCF_000203835.1_ASM20383v1_protein.faa"
    "$BASE_DIR/data/S_fragile/GCF_039534445.1_ASM3953444v1_protein.faa"
    "$BASE_DIR/data/S_roseum/GCF_000024865.1_ASM2486v1_protein.faa"
    "$BASE_DIR/data/S_vulgare/GCF_042428775.1_ASM4242877v1_protein.faa"
    "$BASE_DIR/data/Sphaerisporangium_aureirubrum/GCF_042658925.1_ASM4265892v1_protein.faa"
)

for proteome in "${PROTEOMES[@]}"; do
    if [[ ! -s "$proteome" ]]; then
        echo "Protein FASTA missing or empty: $proteome" >&2
        exit 1
    fi
done

mkdir -p "$(dirname "$DB")" "$OUTPUT_DIR"

for proteome in "${PROTEOMES[@]}"; do
    organism=$(basename "$(dirname "$proteome")")

    awk -v org="$organism" '
        /^>/ {
            id = $1
            sub(/^>/, "", id)
            sub(/^ref\|/, "", id)
            sub(/\|$/, "", id)

            print ">" org "__" id
            next
        }
        { print }
    ' "$proteome"

done | makeblastdb \
    -in - \
    -dbtype prot \
    -parse_seqids \
    -title "Comparative proteomes" \
    -out "$DB"

# Proteins to search
PROTEINS=(
    SsgA
    SsgB
    SsgC
    SsgD
    SsgE
    SsgF
    SsgG
)

# Run BLASTP for each protein
for protein in "${PROTEINS[@]}"; do
    QUERY="$QUERY_DIR/${protein}.faa"
    OUTPUT="$OUTPUT_DIR/${protein}_hits.tsv"

    if [[ ! -f "$QUERY" ]]; then
        echo "Query file not found: $QUERY" >&2
        exit 1
    fi

    echo "Running BLASTP for $protein..."

    blastp \
        -query "$QUERY" \
        -db "$DB" \
        -evalue 1e-5 \
        -outfmt "6 qseqid sseqid pident length qlen slen qcovs evalue bitscore" \
        -out "$OUTPUT"

    echo "Completed: $OUTPUT"
done

echo "All BLASTP searches completed."
