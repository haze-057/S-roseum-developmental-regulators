#!/usr/bin/env bash
set -euo pipefail

BASE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DATA_DIR=$1
mkdir -p "$DATA_DIR"

ASSEMBLY=$2
FILE_NAME=$3

datasets download genome accession "$ASSEMBLY" \
    --include genome,protein,gff3,gbff \
    --filename "$DATA_DIR/$FILE_NAME"

echo "Downloaded $ASSEMBLY to $DATA_DIR/$FILE_NAME"

unzip -o "$DATA_DIR/$FILE_NAME" -d "$DATA_DIR"

echo "Data downloaded to: $DATA_DIR"

python3 - "$BASE_DIR" "$DATA_DIR" "$ASSEMBLY" <<'PY'
import sys
import json
import shutil
import filecmp
from pathlib import Path

base_dir = Path(sys.argv[1])
data_dir = Path(sys.argv[2]).resolve()
assembly = sys.argv[3]

with open(base_dir / "config/metadata.json") as f:
    metadata = json.load(f)

genome = next(
    entry for entry in metadata["genomes"].values()
    if entry.get("assembly_accession") == assembly
)

source_dir = data_dir / "ncbi_dataset/data" / assembly

genome_fastas = list(source_dir.glob("*_genomic.fna"))
if not genome_fastas:
    genome_fastas = list(source_dir.glob("genomic.fna"))

if len(genome_fastas) != 1:
    raise ValueError(f"Expected one genomic FASTA in {source_dir}")

sources = {
    "genome": genome_fastas[0],
    "genbank": source_dir / "genomic.gbff",
    "proteome": source_dir / "protein.faa",
}

for kind, source in sources.items():
    target = base_dir / genome["files"][kind]

    if not source.is_file():
        raise FileNotFoundError(source)

    target.parent.mkdir(parents=True, exist_ok=True)

    if source.resolve() == target.resolve():
        continue

    if target.exists():
        if not filecmp.cmp(source, target, shallow=False):
            raise ValueError(f"Existing file differs: {target}")
    else:
        shutil.copy2(source, target)

    print(f"{kind}: {target}")
PY

echo "Data downloaded and organized: $ASSEMBLY"