import json
import subprocess
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[2]

with open(BASE_DIR / "config/metadata.json") as f:
    metadata = json.load(f)

def download_genomes(metadata: dict) -> None:
    for organism, organism_data in metadata.get("genomes", {}).items():
        if organism_data.get("assembly_accession"):
            print(f"Downloading genome for {organism}...")
            subprocess.run(
                [
                    "bash",
                    str(BASE_DIR / "scripts/download_data/download_genomes.sh"),
                    str(BASE_DIR / f"data/{organism}"),
                    organism_data.get("assembly_accession"),
                    f"{organism}.zip",
                ],
                check=True,
            )

if __name__ == "__main__":
    download_genomes(metadata)