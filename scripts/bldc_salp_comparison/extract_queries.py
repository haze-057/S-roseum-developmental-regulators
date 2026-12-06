import json
from pathlib import Path

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

BASE_DIR = Path(__file__).resolve().parents[2]

with open(BASE_DIR / "config/metadata.json") as f:
    metadata = json.load(f)

queries = metadata["analyses"]["bldc_salp_comparison"]["queries"]
proteome = BASE_DIR / metadata["genomes"]["S_roseum"]["files"]["proteome"]

proteins = {}
for record in SeqIO.parse(proteome, "fasta"):
    protein_id = record.id.split("|")[1] if record.id.startswith("ref|") else record.id
    proteins[protein_id] = record.seq

output_dir = BASE_DIR / "results/bldc_salp_comparison/queries"
output_dir.mkdir(parents=True, exist_ok=True)

for name, protein_id in queries.items():
    if protein_id not in proteins:
        raise ValueError(f"Protein {protein_id} not found")

    sequence = SeqRecord(proteins[protein_id], id=name, description=protein_id)
    output = output_dir / f"{name}.faa"

    SeqIO.write([sequence], output, "fasta")
    print(f"Extracted {protein_id} to {output}")