import csv
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import TextIO

from Bio import SeqIO
from process_blastp_res import blastp_file_processing

BASE_DIR = Path(__file__).resolve().parents[2]
    
def make_fasta(data_path: Path, temp_dir: Path, protein_id: str, protein_name: str) -> None:
    with open(data_path) as fasta_file:
        for record in SeqIO.parse(fasta_file, "fasta"):
            if record.id == protein_id or record.id == f"ref|{protein_id}|":
                SeqIO.write(record, temp_dir / f"{protein_name}_{protein_id}.fasta", "fasta")
                return
    raise ValueError(f"Protein {protein_id} not found in {data_path}")
            
def rec_blast(blast_res: TextIO, metadata: dict) -> None:
    results_dir = BASE_DIR / "results/reciprocal_blast"
    results_dir.mkdir(parents=True, exist_ok=True)
    output_path = results_dir / "processed_reciprocal_blast_results.csv"

    with TemporaryDirectory(dir=results_dir) as directory:
        temp_dir = Path(directory)
        temp_output = temp_dir / output_path.name
        searched = set()
        with open(temp_output, "w") as output_file:
            print(
                "protein,query_id,subject_id,percent_identity,alignment_length,"
                "query_length,subject_length,query_coverage,e_value,bit_score,organism",
                file=output_file
            )
            for row in csv.DictReader(blast_res):
                protein = row["protein"]
                subject_id = row["subject_id"].removeprefix("ref|").removesuffix("|")
                ref_organism = row["ref_organism"]
                candidate = (protein, subject_id, ref_organism)
                if candidate in searched:
                    continue
                searched.add(candidate)

                make_fasta(
                    data_path=BASE_DIR / metadata["genomes"]["S_roseum"]["files"]["proteome"],
                    temp_dir=temp_dir,
                    protein_id=subject_id,
                    protein_name=protein
                )
                print(f"Running reciprocal BLAST for {protein}...")
                query_path = temp_dir / f"{protein}_{subject_id}.fasta"
                blastp_path = temp_dir / f"{protein}_{subject_id}_reciprocal_blast.txt"
                db_path = BASE_DIR / "data/blast_db" / ref_organism
                fasta_path = BASE_DIR / metadata["genomes"][ref_organism]["files"]["proteome"]
                subprocess.run(
                    [
                        "bash",
                        str(BASE_DIR / "scripts/run_blastp.sh"),
                        str(query_path),
                        str(blastp_path),
                        str(fasta_path),
                        str(db_path),
                    ],
                    check=True,
                )
                with open(blastp_path) as blastp_file:
                    blastp_file_processing(protein, blastp_file, output_file, ref_organism)

        temp_output.replace(output_path)


if __name__ == "__main__":
    with open(BASE_DIR / "config/metadata.json") as f:
        metadata = json.load(f)
    with open(BASE_DIR / "results/blastp_res" / "processed_blastp_results.csv", "r") as blast_res:
        rec_blast(blast_res, metadata)
