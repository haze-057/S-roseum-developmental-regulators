import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from process_blastp_res import rank_hits

BASE_DIR = Path(__file__).resolve().parents[2]

with open(BASE_DIR / "config/metadata.json") as f:
    metadata = json.load(f)


def normalize_id(protein_id: str) -> str:
    return protein_id.rsplit("__", 1)[-1].removeprefix("ref|").removesuffix("|")

def find_reference_ids(protein: str) -> set[str]:
    ref = metadata["reference_proteins"][protein]
    organism = metadata["genomes"][ref["organism"]]

    # Use the annotated locus tag when available
    if "locus_tag" in ref:
        genbank_path = BASE_DIR / organism["files"]["genbank"]

        for record in SeqIO.parse(genbank_path, "genbank"):
            for feature in record.features:
                if feature.type != "CDS":
                    continue

                qualifiers = feature.qualifiers
                locus_tags = (
                    qualifiers.get("locus_tag", [])
                    + qualifiers.get("old_locus_tag", [])
                )

                if ref["locus_tag"] in locus_tags:
                    return {
                        normalize_id(qualifiers["protein_id"][0])
                    }

        raise ValueError(f"Locus {ref['locus_tag']} not found")

    # Fallback for references without locus tags, such as SsgB
    sequence = str(
        SeqIO.read(BASE_DIR / ref["fasta"], "fasta").seq
    ).rstrip("*")

    proteome_path = BASE_DIR / organism["files"]["proteome"]

    matches = {
        normalize_id(record.id)
        for record in SeqIO.parse(proteome_path, "fasta")
        if str(record.seq).rstrip("*") == sequence
    }

    if not matches:
        raise ValueError(f"Reference protein {protein} not found")

    return matches


def select_reference_hits() -> None:
    input_path = (
        BASE_DIR / "results/reciprocal_blast"
        / "processed_reciprocal_blast_results.csv"
    )
    output_path = (
        BASE_DIR / "results/reciprocal_blast"
        / "reference_hits.csv"
    )

    df = pd.read_csv(input_path)

    df["query_id"] = df["query_id"].map(normalize_id)
    df = rank_hits(df, ["protein", "query_id", "organism"], "hit_position")

    results = []

    for protein, group in df.groupby("protein"):
        reference_ids = find_reference_ids(protein)

        selected = group[
            group["subject_id"].map(normalize_id).isin(reference_ids)
        ]

        results.append(selected)

    result = pd.concat(results, ignore_index=True) if results else df.iloc[0:0].copy()
    result.to_csv(output_path, index=False)


if __name__ == "__main__":
    select_reference_hits()
