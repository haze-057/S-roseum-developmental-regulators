#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

python3 scripts/find_homologs/find_homologs.py
python3 scripts/find_homologs/process_blastp_res.py
python3 scripts/find_homologs/rec_blast.py
python3 scripts/find_homologs/filter_reciprocal_hits.py
python3 scripts/find_homologs/classify_reciprocal_hits.py