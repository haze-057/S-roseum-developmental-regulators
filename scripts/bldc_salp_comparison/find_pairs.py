from pathlib import Path

import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]

input_file = BASE_DIR / "results/bldc_salp_comparison/hit_positions.csv"
output_file = BASE_DIR / "results/bldc_salp_comparison/gene_pairs.csv"

def find_pairs(hits: pd.DataFrame) -> pd.DataFrame:
    # Both queries from one protein family identify candidate loci.
    families = {
        "BldC_chr": "BldC",
        "BldC_pl": "BldC",
        "SALP_chr": "SALP",
        "SALP_pl": "SALP"
    }

    unknown = hits.loc[~hits["protein"].isin(families), "protein"].astype(str).unique()
    if len(unknown):
        raise ValueError(f"Unknown query family: {', '.join(sorted(unknown))}")

    hits = hits.assign(family=hits["protein"].map(families))

    # Remove repeated hits from different queries to the same CDS.
    loci = hits.drop_duplicates(
        subset=["organism", "assembly_accession", "record_id", "cds_index", "family"]
    )

    pairs = []

    for (organism, assembly, record_id), group in loci.groupby(
        ["organism", "assembly_accession", "record_id"]
    ):
        bldc_genes = group[group["family"] == "BldC"]
        salp_genes = group[group["family"] == "SALP"]

        for _, bldc in bldc_genes.iterrows():
            for _, salp in salp_genes.iterrows():
                left, right = sorted(
                    [bldc, salp], key=lambda gene: gene["start"]
                )

                pairs.append({
                    "organism": organism,
                    "assembly_accession": assembly,
                    "record_id": record_id,
                    "bldc_id": bldc["subject_id"],
                    "salp_id": salp["subject_id"],
                    "bldc_locus_tag": bldc["locus_tag"],
                    "salp_locus_tag": salp["locus_tag"],
                    "bldc_cds_index": bldc["cds_index"],
                    "salp_cds_index": salp["cds_index"],
                    "cds_between": abs(
                        bldc["cds_index"] - salp["cds_index"]
                    ) - 1,
                    "nt_between": int(right["start"] - left["end"] - 1),
                    "same_strand": bldc["strand"] == salp["strand"]
                })

    result = pd.DataFrame(pairs, columns=[
        "organism", "assembly_accession", "record_id", "bldc_id", "salp_id",
        "bldc_locus_tag", "salp_locus_tag", "bldc_cds_index", "salp_cds_index",
        "cds_between", "nt_between", "same_strand"
    ])
    return result.sort_values(["organism", "cds_between"])


if __name__ == "__main__":
    result = find_pairs(pd.read_csv(input_file))
    result.to_csv(output_file, index=False)
    print(f"Found {len(result)} candidate gene pairs")
