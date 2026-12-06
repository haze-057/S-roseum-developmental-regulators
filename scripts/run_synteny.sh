#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

run_mode() {
    python3 scripts/genomic_contexts_comp/genome_to_cds_context.py "$@"
    bash scripts/genomic_contexts_comp/all-vs-all_blast.sh "$@"
    python3 scripts/genomic_contexts_comp/tsv_processing.py "$@"
    python3 scripts/genomic_contexts_comp/plot_build.py "$@"
}

run_mode
run_mode --bldc
run_mode --bldc-seven
run_mode --roseum-subroseum