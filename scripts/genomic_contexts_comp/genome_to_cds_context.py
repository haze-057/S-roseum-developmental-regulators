import argparse
import json
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from pydantic import BaseModel


class organism_with_target(BaseModel):
    organism: str
    fasta_path: Path
    target_id: str
    genbank_path: Path


def genome_to_cds_context(
    organism: organism_with_target, flank: int
) -> pd.DataFrame:

    genome_fasta = organism.fasta_path
    genbank_path = organism.genbank_path

    fasta_descriptions = {
        record.id: record.description.removeprefix(record.id).strip()
        for record in SeqIO.parse(genome_fasta, "fasta")
    }

    target_id = organism.target_id
    organism_name = organism.organism

    for record in SeqIO.parse(genbank_path, "genbank"):
        if record.id not in fasta_descriptions:
            continue

        genes = []

        for feature in record.features:
            if feature.type != "CDS":
                continue

            qualifiers = feature.qualifiers
            product = qualifiers.get("product", [None])[0]
            gene = qualifiers.get("gene", [None])[0]

            genes.append({
                "protein_id": qualifiers.get("protein_id", [None])[0],
                "locus_tag": qualifiers.get("locus_tag", [None])[0],
                "start": int(feature.location.start),
                "end" : int(feature.location.end),
                "strand": {1: "+", -1: "-", 0: "?"}.get(
                    feature.location.strand, "."
                ),
                "annotation": product or gene,
            })

        genes.sort(key=lambda gene: gene["start"])

        for target_index, gene in enumerate(genes):
            if target_id not in (
                gene["protein_id"], gene["locus_tag"]
            ):
                continue

            
            circular = record.annotations.get("topology") == "circular"

            if circular:
                if len(genes) < 2 * flank + 1:
                    raise ValueError(
                        f"Not enough CDS on circular replicon {record.id}"
                    )

                indices = [
                    (target_index + offset) % len(genes)
                    for offset in range(-flank, flank + 1)
                ]

            else:
                if (target_index < flank or
                    len(genes) - target_index - 1 < flank):
                    raise ValueError(
                        f"Less than {flank} neighbours: "
                        f"{organism_name}, {record.id}"
                    )

                indices = list(range(
                    target_index - flank,
                    target_index + flank + 1
                ))

            neighbors = [genes[i] for i in indices]

            # Handle circular regions crossing coordinate zero
            if indices[0] > indices[-1]:
                intervals = [
                    (neighbors[0]["start"], len(record.seq)),
                    (0, neighbors[-1]["end"])
                ]
            else:
                intervals = [
                    (neighbors[0]["start"], neighbors[-1]["end"])
                ]

            region_seq = "".join(
                str(record.seq[start:end]).upper()
                for start, end in intervals
            )

            contains_gap = "N" * 10 in region_seq

            contains_gap |= any(
                feature.type == "assembly_gap"
                and int(feature.location.start) < end
                and int(feature.location.end) > start
                for feature in record.features
                for start, end in intervals
            )

            if contains_gap:
                raise ValueError(
                    f"Assembly gap in neighborhood: "
                    f"{organism_name}, {record.id}"
                )

            rows = []

            for offset, neighbor in zip(
                range(-flank, flank + 1), neighbors
            ):
                rows.append({
                    "Organism": organism_name,
                    "protein_id": neighbor["protein_id"],
                    "locus_tag": neighbor["locus_tag"],
                    "Gene(annotation)": neighbor["annotation"],
                    "position count from target cds": offset,
                    "strand": neighbor["strand"],
                    "replicon": record.id,
                    "start": neighbor["start"],
                    "end": neighbor["end"],
                })

            return pd.DataFrame(rows)

    raise ValueError(
        f"Target {target_id} not found in {organism_name}"
    )



def for_blast_proteins(organisms: dict) -> pd.DataFrame:
    results = []

    for name, desc in organisms.items():
        df = genome_to_cds_context(desc, 10)

        df["Region"] = name

        results.append(df)
        print(f"Added proteins from {name}")

    return pd.concat(results, ignore_index=True)


def proteins_to_fasta(
    pr_table: pd.DataFrame, files_paths: dict, base_dir: Path, *,
    output: Path | None = None,
):
    records = []

    for organism, group in pr_table.groupby("Organism"):
        proteome_path = base_dir / files_paths[organism]

        proteins = {
            record.id.removeprefix("ref|").removesuffix("|"): record
            for record in SeqIO.parse(proteome_path, "fasta")
        }

        for _, row in group.iterrows():
            protein_id = row["protein_id"]

            if pd.isna(protein_id):
                print(f"Skipping CDS without protein ID: {row['locus_tag']}")
                continue

            if protein_id not in proteins:
                raise ValueError(
                    f"Protein {protein_id} not found in {organism}"
                )

            record = proteins[protein_id]

            region = row["Region"].replace(" ", "_").replace(".", "")
            if region == "Sphaerisporangium_aureirubrum":
                region = "S_aureirubrum"

            records.append(
                SeqRecord(
                    record.seq,
                    id=f"{region}__{protein_id}__{row['locus_tag']}",
                    description=""
                )
            )

    if output is None:
        output = base_dir / "results/neighborhoods.faa"
    output.parent.mkdir(parents=True, exist_ok=True)

    SeqIO.write(records, output, "fasta")
    print(f"Exported {len(records)} proteins to {output}")


BASE_DIR = Path(__file__).resolve().parents[2]

organisms = {
    "S. roseum chromosome": organism_with_target(
        organism="S. roseum",
        fasta_path=BASE_DIR / "data/S_roseum/GCF_000024865.1_ASM2486v1_genomic.fna",
        genbank_path=BASE_DIR / "data/S_roseum/GCF_000024865.1_ASM2486v1_genomic.gbff",
        target_id="WP_012892610.1",
    ),
    "S. roseum plasmid": organism_with_target(
        organism="S. roseum",
        fasta_path=BASE_DIR / "data/S_roseum/GCF_000024865.1_ASM2486v1_genomic.fna",
        genbank_path=BASE_DIR / "data/S_roseum/GCF_000024865.1_ASM2486v1_genomic.gbff",
        target_id="WP_012895742.1",
    ),
    "S. coelicolor": organism_with_target(
        organism="S. coelicolor",
        fasta_path=BASE_DIR / "data/S_coelicolor/GCF_000203835.1_ASM20383v1_genomic.fna",
        genbank_path=BASE_DIR / "data/S_coelicolor/GCF_000203835.1_ASM20383v1_genomic.gbff",
        target_id="WP_004002642.1",
    ),
    "A. missouriensis": organism_with_target(
        organism="A. missouriensis",
        fasta_path=BASE_DIR / "data/A_missouriensis/GCF_000284295.1_ASM28429v1_genomic.fna",
        genbank_path=BASE_DIR / "data/A_missouriensis/GCF_000284295.1_ASM28429v1_genomic.gbff",
        target_id="WP_014446635.1",
    ),
    "S. vulgare": organism_with_target(
        organism="S. vulgare",
        fasta_path=BASE_DIR / "data/S_vulgare/GCF_042428775.1_ASM4242877v1_genomic.fna",
        genbank_path=BASE_DIR / "data/S_vulgare/GCF_042428775.1_ASM4242877v1_genomic.gbff",
        target_id="WP_184547867.1",
    ),
    "Sphaerisporangium aureirubrum": organism_with_target(
        organism="Sphaerisporangium aureirubrum",
        fasta_path=BASE_DIR / "data/Sphaerisporangium_aureirubrum/GCF_042658925.1_ASM4265892v1_genomic.fna",
        genbank_path=BASE_DIR / "data/Sphaerisporangium_aureirubrum/GCF_042658925.1_ASM4265892v1_genomic.gbff",
        target_id="WP_347627298.1",
    ),
    "S. fragile": organism_with_target(
        organism="S. fragile",
        fasta_path=BASE_DIR / "data/S_fragile/GCF_039534445.1_ASM3953444v1_genomic.fna",
        genbank_path=BASE_DIR / "data/S_fragile/GCF_039534445.1_ASM3953444v1_genomic.gbff",
        target_id="WP_012892610.1",
    ),
    "F. alni": organism_with_target(
        organism="F. alni",
        fasta_path=BASE_DIR / "data/F_alni/GCF_000058485.1_ASM5848v1_genomic.fna",
        genbank_path=BASE_DIR / "data/F_alni/GCF_000058485.1_ASM5848v1_genomic.gbff",
        target_id="WP_009739629.1",
    )
}

files_paths = {
    "S. roseum" : "data/S_roseum/GCF_000024865.1_ASM2486v1_protein.faa",
    "S. coelicolor" : "data/S_coelicolor/GCF_000203835.1_ASM20383v1_protein.faa",
    "A. missouriensis" : "data/A_missouriensis/GCF_000284295.1_ASM28429v1_protein.faa",
    "S. vulgare" : "data/S_vulgare/GCF_042428775.1_ASM4242877v1_protein.faa",
    "Sphaerisporangium aureirubrum" : "data/Sphaerisporangium_aureirubrum/GCF_042658925.1_ASM4265892v1_protein.faa",
    "S. fragile" : "data/S_fragile/GCF_039534445.1_ASM3953444v1_protein.faa",
    "F. alni" : "data/F_alni/GCF_000058485.1_ASM5848v1_protein.faa"
}

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Extract genomic neighborhoods.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--bldc", action="store_true", help="Extract the BldC panel.")
    group.add_argument("--bldc-seven", action="store_true", help="Extract the seven-organism BldC panel.")
    group.add_argument("--roseum-subroseum", action="store_true", help="Extract the roseum and subroseum BldC-like–SALP panel.")
    args = parser.parse_args()

    panel = organisms
    output_dir = BASE_DIR / "results"
    if args.roseum_subroseum:
        output_dir /= "roseum_subroseum"
        with open(BASE_DIR / "config/metadata.json", encoding="utf-8") as f:
            genomes = json.load(f)["genomes"]

        targets = {
            "Sro_pl": ("S_roseum", "NC_013596.1", "WP_043658718.1", "WP_012895742.1"),
            "Ssu_chr": (
                "S_subroseum", "NZ_FZOD01000078.1", "WP_245878899.1", "WP_089212943.1"
            ),
        }
        panel = {}
        files_paths = {}
        for region, (genome, _, bldc, _) in targets.items():
            files = genomes[genome]["files"]
            panel[region] = organism_with_target(
                organism=genome,
                fasta_path=BASE_DIR / files["genome"],
                target_id=bldc,
                genbank_path=BASE_DIR / files["genbank"],
            )
            files_paths[genome] = files["proteome"]
    elif args.bldc or args.bldc_seven:
        output_dir /= "bldc_seven" if args.bldc_seven else "bldc"
        roseum = organisms["S. roseum chromosome"]
        coelicolor = organisms["S. coelicolor"]
        panel = {
            "Sco_chr": coelicolor.model_copy(update={"target_id": "WP_003949541.1"}),
            "Sro_chr1": roseum.model_copy(update={"target_id": "WP_012895355.1"}),
            "Sro_chr2": roseum.model_copy(update={"target_id": "WP_012887349.1"}),
            "Sro_pl": roseum.model_copy(update={"target_id": "WP_043658718.1"}),
        }
        if args.bldc_seven:
            panel = {
                "Sco_chr": panel["Sco_chr"],
                "Sro_chr1": panel["Sro_chr1"],
                "Sro_pl": panel["Sro_pl"],
                "Svu_chr": organisms["S. vulgare"].model_copy(update={"target_id": "WP_013133571.1"}),
                "Sfr_chr": organisms["S. fragile"].model_copy(update={"target_id": "WP_013133571.1"}),
                "Sau_chr": organisms["Sphaerisporangium aureirubrum"].model_copy(update={"target_id": "WP_013133571.1"}),
                "Fal_chr": organisms["F. alni"].model_copy(update={"target_id": "WP_009741343.1"}),
                "Ami_chr": organisms["A. missouriensis"].model_copy(update={"target_id": "WP_014687221.1"}),
            }

    result = for_blast_proteins(panel)
    if args.roseum_subroseum:
        result["comparison_target"] = ""
        for region, (_, replicon, bldc, salp) in targets.items():
            selected = result["Region"] == region
            neighborhood = result.loc[selected]
            if not neighborhood["replicon"].eq(replicon).all() or salp not in neighborhood["protein_id"].values:
                raise ValueError(f"{region}: expected both targets on {replicon}")
            result.loc[selected & result["protein_id"].eq(bldc), "comparison_target"] = "BldC-like"
            result.loc[selected & result["protein_id"].eq(salp), "comparison_target"] = "SALP"

    proteins_to_fasta(result, files_paths, BASE_DIR, output=output_dir / "neighborhoods.faa")
    result.to_json(output_dir / "neighborhoods.json", orient="records", indent=2)
