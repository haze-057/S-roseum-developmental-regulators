import json
from pathlib import Path
from typing import TextIO

import pandas as pd

BASE_DIR = Path(__file__).resolve().parents[2]


def process_blastp_results(metadata: dict) -> None:
    output_path = BASE_DIR / "results/blastp_res" / "processed_blastp_results.csv"
    with open(BASE_DIR / "results/blastp_res" / "processed_blastp_results.csv", "w") as output_file:
        print("protein,query_id,subject_id,percent_identity,alignment_length,query_length,subject_length,query_coverage,e_value,bit_score,ref_organism", file=output_file)
        for protein in metadata.get("analyses", {}).get("developmental_regulators", {}).keys():  # noqa: SIM118
            print(f"Processing BLASTP results for {protein}...")
            with open(BASE_DIR / "results/blastp_res" / f"{protein}_S_roseum_homologs.txt", "r") as file:
                organism =metadata.get("reference_proteins", {}).get(protein, {}).get("organism")
                blastp_file_processing(protein, file, output_file, organism)
    df = pd.read_csv(output_path)

    rank_hits(df, ["protein", "query_id"], "forward_rank").to_csv(output_path, index=False)


def rank_hits(df: pd.DataFrame, query_columns: list[str], rank_column: str) -> pd.DataFrame:
    # Keep one HSP per subject: highest bit score, then lowest E-value.
    # For exact HSP ties retain input order. Break rank ties between subjects by accession.
    df = df.copy()
    df["subject_id"] = df["subject_id"].str.replace(r"^ref\|(.+)\|$", r"\1", regex=True)
    df = df.sort_values(
        [*query_columns, "bit_score", "e_value", "subject_id"],
        ascending=[True] * len(query_columns) + [False, True, True],
        kind="stable"
    ).drop_duplicates([*query_columns, "subject_id"]).copy()
    df[rank_column] = df.groupby(query_columns).cumcount() + 1
    return df


def blastp_file_processing(protein: str, blastp_file: TextIO, output_file: TextIO, organism: str) -> None:
    for line in blastp_file:
        fields = line.strip().split("\t")
        query_id, subject_id, percent_identity, alignment_length, query_length, subject_length, query_coverage, e_value, bit_score = fields
        print(f"{protein},{query_id},{subject_id},{percent_identity},{alignment_length},{query_length},{subject_length},{query_coverage},{e_value},{bit_score},{organism}", file=output_file)

if __name__ == "__main__":
    with open(BASE_DIR / "config/metadata.json") as f:
        metadata = json.load(f)
    process_blastp_results(metadata)
