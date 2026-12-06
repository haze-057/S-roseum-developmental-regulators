import csv
import json
from pathlib import Path

from Bio import SeqIO

BASE_DIR = Path(__file__).resolve().parents[2]


def process_positions(metadata: dict, input_file: Path, output_file: Path) -> None:
    with open(input_file) as f:
        reader = csv.DictReader(f)
        columns = reader.fieldnames or []
        if "assembly_accession" not in columns:
            raise ValueError("BLAST results lack assembly_accession. Rerun search.py for the configured assemblies.")
        hits = list(reader)

    genomes = metadata["genomes"]
    for hit in hits:
        expected = genomes[hit["organism"]]["assembly_accession"]
        if hit["assembly_accession"] != expected:
            raise ValueError(
                f"{hit['organism']}: BLAST results are for {hit['assembly_accession']}, expected {expected}"
            )

    positions = {}
    for organism in {hit["organism"] for hit in hits}:
        genbank = BASE_DIR / genomes[organism]["files"]["genbank"]
        positions[organism] = {}

        with open(genbank) as genbank_file:
            for record in SeqIO.parse(genbank_file, "genbank"):
                cds_list = sorted(
                    (feature for feature in record.features if feature.type == "CDS"),
                    key=lambda feature: int(feature.location.start)
                )

                for index, feature in enumerate(cds_list):
                    protein_id = feature.qualifiers.get("protein_id", [None])[0]
                    if protein_id:
                        positions[organism].setdefault(protein_id, []).append({
                            "record_id": record.id,
                            "locus_tag": feature.qualifiers.get("locus_tag", [""])[0],
                            "cds_index": index,
                            "start": int(feature.location.start) + 1,
                            "end": int(feature.location.end),
                            "strand": feature.location.strand
                        })

    rows = []
    unmatched = set()
    for hit in hits:
        protein_id = hit["subject_id"].removeprefix("ref|").removesuffix("|")
        matches = positions[hit["organism"]].get(protein_id, [])
        if not matches:
            unmatched.add(f"{hit['organism']} {hit['assembly_accession']} {hit['subject_id']}")
        rows.extend({**hit, **match} for match in matches)

    if unmatched:
        raise ValueError("Protein IDs not found in configured GenBank files:\n" + "\n".join(sorted(unmatched)))

    with open(output_file, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=columns + ["record_id", "locus_tag", "cds_index", "start", "end", "strand"]
        )
        writer.writeheader()
        writer.writerows(rows)

    print(f"Results saved to {output_file}")


if __name__ == "__main__":
    with open(BASE_DIR / "config/metadata.json") as f:
        metadata = json.load(f)
    results_dir = BASE_DIR / "results/bldc_salp_comparison"
    process_positions(
        metadata, results_dir / "bldc_salp_comparison_results.csv", results_dir / "hit_positions.csv"
    )
