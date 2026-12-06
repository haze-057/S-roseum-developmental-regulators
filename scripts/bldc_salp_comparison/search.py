import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

BASE_DIR = Path(__file__).resolve().parents[2]

def results_to_csv(temp_dir: Path, output_path: Path, assemblies: dict) -> None:
    output_path.parent.mkdir(parents=True, exist_ok=True)

    with open(output_path, "w") as output_file:
        output_file.write("protein,query_id,subject_id,percent_identity,alignment_length,"
                          "query_length,subject_length,query_coverage,e_value,bit_score,organism,assembly_accession\n")

        for result_file in Path(temp_dir).glob("*_blastp.txt"):
            with open(result_file, "r") as blastp_file:
                for line in blastp_file:
                    if line.startswith("#") or not line.strip():
                        continue

                    fields = line.strip().split("\t")
                    protein = fields[0]
                    organism = result_file.name.removeprefix(f"{protein}_").removesuffix("_blastp.txt")

                    output_file.write(",".join([protein, *fields, organism, assemblies[organism]]) + "\n")

def search(metadata: dict, output_path: Path) -> None:
    assemblies = {}
    with TemporaryDirectory() as temp_dir:
        for organism in metadata.get("analyses", {}).get("bldc_salp_comparison", {}).get("target_genomes", []):
            organism_data = metadata.get("genomes", {}).get(organism)
            if organism_data:
                assemblies[organism] = organism_data["assembly_accession"]
                proteome_path = Path(organism_data.get("files").get("proteome"))
                for protein in metadata.get("analyses", {}).get("bldc_salp_comparison", {}).get("queries", []):
                    print(f"Searching for {protein} in {organism}...")
                    subprocess.run(
                        [
                            "bash",
                            str(BASE_DIR / "scripts/run_blastp.sh"),
                            str(BASE_DIR / "results/bldc_salp_comparison/queries" / f"{protein}.faa"),
                            str(Path(temp_dir) / f"{protein}_{organism}_blastp.txt"),
                            str(BASE_DIR / proteome_path),
                            str(Path(temp_dir) / organism),
                        ],
                        check=True,
                    )
            else:
                raise ValueError(f"No metadata found for organism: {organism}")
        results_to_csv(Path(temp_dir), output_path, assemblies)

if __name__ == "__main__":
    with open(BASE_DIR / "config/metadata.json") as f:
        metadata = json.load(f)
    output_path = BASE_DIR / "results/bldc_salp_comparison" / "bldc_salp_comparison_results.csv"
    search(metadata, output_path)