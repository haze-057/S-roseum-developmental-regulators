import json
import subprocess
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[2]

with open(BASE_DIR / "config/metadata.json") as f:
    metadata = json.load(f)

def blastp(metadata: dict) -> None:
    for protein, characteristics in metadata.get("analyses", {}).get("developmental_regulators", {}).items():
        print(f"Finding homologs for {protein}...")
        ref_protein = metadata.get("reference_proteins", {}).get(characteristics.get("reference"))
        for target in characteristics.get("targets", []):
            find_homologs(
                ref_protein_name=characteristics.get("reference"),
                ref_protein_path=ref_protein.get("fasta"),
                target_name=target.get("genome"),
                target_proteome_path=metadata.get("genomes").get(target.get("genome")).get("files").get("proteome")
            )

def find_homologs(ref_protein_name: str, ref_protein_path: str, target_name: str,target_proteome_path: str) -> None:
    query_path = BASE_DIR / ref_protein_path
    output_path = BASE_DIR / "results/blastp_res/" / f"{ref_protein_name}_{target_name}_homologs.txt"
    script_path = BASE_DIR / "scripts/run_blastp.sh"
    proteome_path = BASE_DIR / target_proteome_path
    db_path = BASE_DIR / "data/blast_db" / target_name
    subprocess.run(
    [
        "bash",
        str(script_path),
        str(query_path),
        str(output_path),
        str(proteome_path),
        str(db_path),
    ],
    check=True,
)

if __name__ == "__main__":
    blastp(metadata)