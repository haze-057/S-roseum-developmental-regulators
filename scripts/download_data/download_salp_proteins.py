from pathlib import Path

import requests

BASE_DIR = Path(__file__).resolve().parents[2]
OUTPUT_DIR = BASE_DIR / "data" / "reference_proteins"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

accessions = {
    "SsgA": "SCO3926",
    "SsgB": "SCO1541",
    "SsgC": "SCO7289",
    "SsgD": "SCO6722",
    "SsgE": "SCO3158",
    "SsgF": "SCO7175",
    "SsgG": "SCO2924",
}


def download_uniprot(name: str, locus_tag: str):
    url = "https://rest.uniprot.org/uniprotkb/search"

    params = {
        "query": f'gene_exact:{locus_tag} AND organism_id:100226',
        "format": "fasta",
        "size": 10,
    }

    response = requests.get(url, params=params, timeout=30)
    response.raise_for_status()

    fasta = response.text.strip()

    if not fasta:
        print(f"Not found: {name} ({locus_tag})")
        return

    records = [
        line for line in fasta.splitlines()
        if line.startswith(">")
    ]

    if len(records) != 1:
        print(
            f"Expected 1 sequence for {name}, "
            f"found {len(records)}"
        )
        return

    output = OUTPUT_DIR / f"{name}.faa"
    output.write_text(fasta + "\n", encoding="utf-8")

    print(f"Downloaded: {name} ({locus_tag})")


for name, accession in accessions.items():
    download_uniprot(name, accession)
