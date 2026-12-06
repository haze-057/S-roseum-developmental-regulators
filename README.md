# Developmental regulator homologs and genomic context in *Streptosporangium roseum*

## About

This project identifies candidate homologs of bacterial developmental regulators in *Streptosporangium roseum* and compares the genomic organization of BldC-like and Ssg-family proteins with that of related actinomycetes.

The workflow includes forward and reciprocal BLASTP searches, comparison of genomic neighborhoods (synteny), and identification of BldC-like–SALP gene pairs in related genomes. Chromosomal and plasmid-associated candidates are analyzed separately where appropriate.

## Cloning the directory

Clone the repository and navigate to its root directory:

```bash
git clone https://github.com/haze-057/S-roseum-developmental-regulators.git
cd S-roseum-developmental-regulators
```

## Requirements

The analysis requires Python 3.11 or later, Bash, NCBI BLAST+ (`blastp`, `makeblastdb`, `blastdbcmd`), NCBI Datasets CLI (`datasets`), `curl`, and `unzip`. Python dependencies are listed in `requirements.txt`.

Install the Python dependencies from the repository root:

```bash
python3 -m pip install -r requirements.txt
```

The provided launchers are intended for Linux. macOS and native Windows execution have not been independently verified; on Windows, a Linux environment such as WSL2 is recommended.

## Input data

Genome and protein sequence files are obtained from NCBI using the provided download scripts. Assemblies, reference proteins, and analysis targets are specified in `config/metadata.json`.

| Organism | Assembly | Role |
| --- | --- | --- |
| *Streptosporangium roseum* DSM 43021 | [GCF_000024865.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000024865.1/) | Main genome; chromosome and plasmid |
| *Streptomyces coelicolor* A3(2) | [GCF_000203835.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000203835.1/) | Reference developmental regulator proteins and comparisons |
| *Streptosporangium subroseum* CGMCC 4.2132 | [GCF_900188345.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_900188345.1/) | Comparison of the BldC-like–SALP genomic region |

Additional assemblies used in the comparative analyses are listed in `config/metadata.json`. The *S. subroseum* comparison region is located on an unclassified contig; its plasmid or chromosomal origin has not been established here.

## Running on Linux

Clone the repository and navigate to its root directory. Install the requirements above, then run the following scripts.

### 1. Download the data

```bash
bash scripts/download_data.sh
```

This downloads configured genomes, prepares the *S. roseum* protein BLAST database, and retrieves the reference protein FASTAs. Downloading is needed for initial setup, not for every analysis run.

### 2. Developmental regulator homolog identification

```bash
bash scripts/run_homologs.sh
```

This performs forward BLASTP searches, ranks candidate homologs, performs reciprocal searches, and classifies reciprocal best-hit candidates.

Results are saved in `results/blastp_res/`, `results/reciprocal_blast/`, and `results/developmental_regulators_summary.csv`.

### 3. Genomic neighborhood and synteny comparison

```bash
bash scripts/run_synteny.sh
```

The script performs four independent comparisons:

- **Default:** SsgB/SALP chromosomal and plasmid-associated neighborhoods.
- **`--bldc`:** BldC-like neighborhoods, including two chromosomal *S. roseum* candidates and the plasmid candidate.
- **`--bldc-seven`:** BldC-like neighborhoods across seven organisms (eight genomic regions).
- **`--roseum-subroseum`:** the BldC-like–SALP region in *S. roseum* and *S. subroseum* CGMCC 4.2132.

Each comparison extracts CDS neighborhoods, performs all-vs-all BLASTP, processes the alignments, and generates SVG and HTML figures. Output directories are listed below.

### 4. BldC–SALP gene proximity

```bash
bash scripts/run_proximity.sh
```

This searches nine related genomes using four chromosome- and plasmid-derived BldC-like/SALP queries, maps homolog candidates to annotated CDSs, and calculates distances between same-record gene pairs.

Results are saved in `results/bldc_salp_comparison/`.

## Methods

- **Homolog identification:** Protein BLASTP searches use an E-value threshold of `1e-5`. Candidate subjects are ranked by their highest-scoring HSP (bit score, then E-value); reciprocal rank-1 hits are marked as reciprocal best-hit candidates.
- **Synteny comparison:** Up to ten annotated CDSs on either side of selected loci are extracted from GenBank records. Neighborhood proteins are compared using BLASTP (`E ≤ 1e-5`); displayed alignments must cover at least 70% of both query and subject protein lengths, measured separately from alignment coordinate spans. Colors and links represent sequence-similarity relationships, not experimentally established orthology.
- **Gene proximity:** BldC-like and SALP candidate loci are paired only within the same assembly and genomic record. Intervening CDS counts and nucleotide distances are reported. No maximum distance or same-strand requirement is imposed when enumerating pairs.

Genomic coordinates in the gene-proximity tables are 1-based and inclusive; intermediate neighborhood JSON coordinates are 0-based and end-exclusive.

## Output files

| Output | Description |
| --- | --- |
| `results/blastp_res/` | Forward BLASTP hits and ranked homolog candidates |
| `results/reciprocal_blast/` | Reciprocal BLASTP hits and candidate classifications |
| `results/developmental_regulators_summary.csv` | Summary of developmental regulator candidates |
| `results/chromosome_synteny.*`, `results/plasmid_comparison.*` | Default SsgB/SALP synteny figures (SVG and HTML) |
| `results/bldc/` | Four-region BldC comparison |
| `results/bldc_seven/` | Seven-organism BldC comparison |
| `results/roseum_subroseum/` | Paired *S. roseum*–*S. subroseum* comparison |
| `results/bldc_salp_comparison/` | Query FASTAs, BLASTP hits, mapped loci, and gene-pair tables |

## Results and limitations

The analysis identifies a chromosomal SsgB-like candidate (`WP_012892610.1`) that meets the reciprocal-best-hit criterion, while the *S. roseum* plasmid SALP candidate (`WP_012895742.1`) does not. BldC-like and SALP genes separated by two intervening CDSs occur both on the *S. roseum* plasmid and on a contig of *S. subroseum* CGMCC 4.2132, with additional local protein similarities supporting conserved neighborhood organization.

These are computational predictions based on sequence similarity and annotated genomic locations. Reciprocal best hits do not prove orthology; gene proximity and conserved synteny do not establish cotranscription, identical function, or horizontal gene transfer. The plotted plasmid gene cluster should not be interpreted as a validated operon without independent operon-prediction evidence.

## Analysis workflow

```mermaid
flowchart TB
    subgraph DOWNLOAD["DATA DOWNLOADING"]
        direction TB
        D0["download_data.sh"]
        D1["scripts/download_data/download_genomes.py"]
        D2["scripts/download_data/download_genomes.sh"]
        DB["makeblastdb: S. roseum proteome"]
        D3["scripts/download_data/download_ref_proteins_data.sh"]

        D0 --> D1 --> D2
        D2 --> DB --> D3
    end

    subgraph INPUT["INPUT DATA"]
        M["config/metadata.json"]
        G["Genome FASTA, GenBank, proteomes"]
        R["Reference protein FASTAs"]
    end

    D2 --> G
    D3 --> R
    M --> D1
    M --> D3

    subgraph HOM["HOMOLOG IDENTIFICATION"]
        direction TB
        H0["run_homologs.sh"]
        H1["scripts/find_homologs/find_homologs.py"]
        H2["scripts/find_homologs/process_blastp_res.py"]
        H3["scripts/find_homologs/rec_blast.py"]
        H4["scripts/find_homologs/filter_reciprocal_hits.py"]
        H5["scripts/find_homologs/classify_reciprocal_hits.py"]
        HO["Regulator summary CSV"]

        H0 --> H1 --> H2 --> H3 --> H4 --> H5 --> HO
        H2 -->|"Forward ranks"| H5
    end

    subgraph SYN["SYNTENY COMPARISON"]
        direction TB
        S0["run_synteny.sh"]
        SM["run_mode(): default, --bldc, --bldc-seven, --roseum-subroseum"]
        S1["scripts/genomic_contexts_comp/genome_to_cds_context.py"]
        S2["scripts/genomic_contexts_comp/all-vs-all_blast.sh"]
        S3["scripts/genomic_contexts_comp/tsv_processing.py"]
        S4["scripts/genomic_contexts_comp/plot_build.py"]
        SO["SVG and HTML figures"]

        S0 --> SM --> S1
        S1 -->|"neighborhoods.faa"| S2
        S2 --> S3 --> S4 --> SO
        S1 -->|"neighborhoods.json"| S4
        SM -.-> S2
        SM -.-> S3
        SM -.-> S4
    end

    subgraph PROX["BldC-SALP PROXIMITY"]
        direction TB
        P0["run_proximity.sh"]
        P1["scripts/bldc_salp_comparison/extract_queries.py"]
        P2["scripts/bldc_salp_comparison/search.py"]
        P3["scripts/bldc_salp_comparison/results_processing.py"]
        P4["scripts/bldc_salp_comparison/find_pairs.py"]
        PO["Gene-pair CSV"]

        P0 --> P1 --> P2 --> P3 --> P4 --> PO
    end

    W["scripts/run_blastp.sh"]

    M --> H1
    M --> S1
    M --> P1
    M --> P2

    G --> H1
    G --> H3
    G --> S1
    G --> P1
    G --> P2
    G --> P3

    R --> H1
    R --> H4

    H1 -.-> W
    H3 -.-> W
    P2 -.-> W

    classDef download fill:#f9ecd4,stroke:#bd903d,color:#614513
    classDef inputs fill:#e7edf5,stroke:#64748b,color:#172033
    classDef homolog fill:#dcefe5,stroke:#358568,color:#123d2e
    classDef synteny fill:#e0eafb,stroke:#4d80c0,color:#193c68
    classDef proximity fill:#fae6e1,stroke:#bf725f,color:#663226
    classDef utility fill:#f0e5f7,stroke:#9266aa,color:#49285d

    class D0,D1,D2,D3,DB download
    class M,G,R inputs
    class H0,H1,H2,H3,H4,H5,HO homolog
    class S0,SM,S1,S2,S3,S4,SO synteny
    class P0,P1,P2,P3,P4,PO proximity
    class W utility
```