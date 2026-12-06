from pathlib import Path

import pandas as pd
from process_blastp_res import rank_hits

BASE_DIR = Path(__file__).resolve().parents[2]

forward = pd.read_csv(
    BASE_DIR / "results/blastp_res/processed_blastp_results.csv"
)

reciprocal = pd.read_csv(
    BASE_DIR / "results/reciprocal_blast/reference_hits.csv"
)

forward = rank_hits(forward, ["protein", "query_id"], "forward_rank")

# Prepare reciprocal ranks
reciprocal = reciprocal[
    ["protein", "query_id", "hit_position"]
].rename(columns={
    "query_id": "subject_id",
    "hit_position": "reciprocal_rank"
})
# A reference sequence can correspond to more than one annotated protein.
reciprocal = reciprocal.groupby(["protein", "subject_id"], as_index=False)["reciprocal_rank"].min()

# Combine both analyses
result = forward.merge(
    reciprocal,
    on=["protein", "subject_id"],
    how="left",
    validate="one_to_one"
)

# Identify strict reciprocal best hits
result["RBH"] = (
    (result["forward_rank"] == 1) &
    (result["reciprocal_rank"] == 1)
)

result.to_csv(
    BASE_DIR / "results/reciprocal_blast/orthology_candidates.csv",
    index=False
)

TOP_N = 3

summary = result[result["forward_rank"] <= TOP_N].copy()
summary = summary.sort_values(["protein", "forward_rank"])

summary.to_csv(
    BASE_DIR / "results/developmental_regulators_summary.csv",
    index=False
)