#!/usr/bin/env bash
set -euo pipefail

# Project root (parent of scripts/)
BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
METADATA="$BASE_DIR/config/metadata.json"

OUTPUT_DIR="$BASE_DIR/data/reference_proteins"
mkdir -p "$OUTPUT_DIR"

# Read protein records from metadata using Python
MANIFEST="$(mktemp)"
TEMP_OUTPUT=""

cleanup() {
    rm -f "$MANIFEST"
    if [[ -n "$TEMP_OUTPUT" ]]; then
        rm -f "$TEMP_OUTPUT"
    fi
}

trap cleanup EXIT

python3 - "$METADATA" > "$MANIFEST" <<'PY'
import json
import sys

with open(sys.argv[1], encoding="utf-8") as f:
    metadata = json.load(f)

for name, info in metadata.get("reference_proteins", {}).items():
    print("\t".join((
        "DOWNLOAD",
        name,
        info["database"],
        str(info["accession"]),
        info["fasta"]
    )))

for name, info in metadata.get("extracted_proteins", {}).items():
    print("\t".join((
        "EXTRACT",
        name,
        info["blast_db"],
        info["protein_id"],
        info["fasta"]
    )))
PY

# Validate FASTA
validate_fasta() {
    local file="$1"

    if [[ ! -s "$file" ]] || ! grep -q '^>' "$file"; then
        echo "Error: invalid or empty FASTA file: $file" >&2
        exit 1
    fi
}

while IFS=$'\t' read -r MODE NAME SOURCE PROTEIN_ID RELATIVE_OUTPUT; do
    OUTPUT="$BASE_DIR/$RELATIVE_OUTPUT"

    mkdir -p "$(dirname "$OUTPUT")"

    TEMP_OUTPUT="${OUTPUT}.partial"
    rm -f "$TEMP_OUTPUT"

    case "$MODE" in
        DOWNLOAD)
            case "$SOURCE" in
                UniProt)
                    curl -fL --retry 3 \
                        "https://rest.uniprot.org/uniprotkb/${PROTEIN_ID}.fasta" \
                        -o "$TEMP_OUTPUT"
                    ;;

                "NCBI Protein"|"NCBI Protein UID")
                    curl -fL --retry 3 --get \
                        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi" \
                        --data-urlencode "db=protein" \
                        --data-urlencode "id=$PROTEIN_ID" \
                        --data-urlencode "rettype=fasta" \
                        --data-urlencode "retmode=text" \
                        -o "$TEMP_OUTPUT"
                    ;;

                *)
                    echo "Error: unsupported database: $SOURCE" >&2
                    exit 1
                    ;;
            esac

            validate_fasta "$TEMP_OUTPUT"
            mv "$TEMP_OUTPUT" "$OUTPUT"

            echo "Downloaded: $OUTPUT"
            ;;

        EXTRACT)
            DB="$BASE_DIR/$SOURCE"

            if ! blastdbcmd -db "$DB" -info >/dev/null 2>&1; then
                echo "Error: BLAST database unavailable: $DB" >&2
                exit 1
            fi

            blastdbcmd \
                -db "$DB" \
                -entry "ref|${PROTEIN_ID}|" \
                -out "$TEMP_OUTPUT"

            validate_fasta "$TEMP_OUTPUT"
            mv "$TEMP_OUTPUT" "$OUTPUT"

            echo "Extracted: $OUTPUT"
            ;;

        *)
            echo "Error: unknown operation: $MODE" >&2
            exit 1
            ;;
    esac

    TEMP_OUTPUT=""

done < "$MANIFEST"
