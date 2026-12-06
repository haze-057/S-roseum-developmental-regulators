import argparse
from pathlib import Path

import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Remove neighborhood BLAST self-hits.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--bldc", action="store_true", help="Process the BldC hits.")
    group.add_argument("--bldc-seven", action="store_true", help="Process the seven-organism BldC hits.")
    group.add_argument("--roseum-subroseum", action="store_true", help="Process the roseum and subroseum hits.")
    args = parser.parse_args()
    results_dir = BASE_DIR / "results"
    if args.bldc:
        results_dir /= "bldc"
    elif args.bldc_seven:
        results_dir /= "bldc_seven"
    elif args.roseum_subroseum:
        results_dir /= "roseum_subroseum"

    blast_res = pd.read_csv(results_dir / "neighborhood_hits.tsv", sep='\t', header=None)
    query_ids = blast_res[0].str.replace(r"^ref\|(.+)\|$", r"\1", regex=True)
    subject_ids = blast_res[1].str.replace(r"^ref\|(.+)\|$", r"\1", regex=True)
    blast_res_pr = blast_res[query_ids != subject_ids].copy()
    blast_res_pr.to_csv(results_dir / "neighborhood_hits.csv", index=False)
