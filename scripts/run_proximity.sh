#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

python3 scripts/bldc_salp_comparison/extract_queries.py
python3 scripts/bldc_salp_comparison/search.py
python3 scripts/bldc_salp_comparison/results_processing.py
python3 scripts/bldc_salp_comparison/find_pairs.py