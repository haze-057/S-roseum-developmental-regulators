#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

python3 scripts/download_data/download_genomes.py

mkdir -p data/blast_db
makeblastdb \
    -in data/S_roseum/GCF_000024865.1_ASM2486v1_protein.faa \
    -dbtype prot -parse_seqids \
    -out data/blast_db/S_roseum_proteins

bash scripts/download_data/download_ref_proteins_data.sh