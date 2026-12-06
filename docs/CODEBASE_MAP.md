# Technical map of the Streptosporangium roseum analysis repository

This document describes the working tree after the Stage 1 proximity and reciprocal BLAST changes. It distinguishes source behavior, evidence in saved artifacts, and execution history. Examples show how to launch the programs. Many examples write to fixed result paths and would replace saved artifacts if executed.

## 1. Repository layout

```text
.
├── .gitignore
├── README.md
├── requirements.txt
├── config/
│   └── metadata.json
├── docs/
│   └── CODEBASE_MAP.md
├── scripts/
│   ├── run_blastp.sh
│   ├── blastp/
│   │   ├── BldD-find.sh
│   │   ├── comp.py
│   │   ├── rev_salp-find.sh
│   │   └── salp-find.sh
│   ├── bldc_salp_comparison/
│   │   ├── extract_queries.py
│   │   ├── search.py
│   │   ├── results_processing.py
│   │   └── find_pairs.py
│   ├── download_data/
│   │   ├── download_genomes.py
│   │   ├── download_genomes.sh
│   │   ├── download_ref_proteins_data.sh
│   │   └── download_salp_proteins.py
│   ├── find_homologs/
│   │   ├── find_homologs.py
│   │   ├── process_blastp_res.py
│   │   ├── rec_blast.py
│   │   ├── filter_reciprocal_hits.py
│   │   └── classify_reciprocal_hits.py
│   └── genomic_contexts_comp/
│       ├── genome_to_cds_context.py
│       ├── all-vs-all_blast.sh
│       ├── tsv_processing.py
│       └── plot_build.py
├── tests/
│   └── test_stage1.py
├── data/
│   ├── A_missouriensis/
│   ├── F_alni/
│   ├── S_album/
│   ├── S_amethystogenes/
│   ├── S_aureirubrum/
│   ├── S_canum/
│   ├── S_carneum/
│   ├── S_coelicolor/
│   ├── S_fragile/
│   ├── S_lutulentum/
│   ├── S_minutum/
│   ├── S_oxazolinicum/
│   ├── S_roseum/
│   ├── S_subroseum/
│   ├── S_vulgare/
│   ├── Sphaerisporangium_aureirubrum/
│   ├── blast_db/
│   └── reference_proteins/
└── results/
    ├── neighborhoods.{faa,json}
    ├── neighborhood_hits.{tsv,csv}
    ├── chromosome_synteny.{svg,html}
    ├── plasmid_comparison.{svg,html}
    ├── developmental_regulators_summary.csv
    ├── blastp_res/
    ├── reciprocal_blast/
    ├── developmental_regulators/
    ├── bldc_salp_comparison/
    │   └── queries/
    ├── bldc/
    │   └── blast_db/
    ├── bldc_seven/
    │   └── blast_db/
    └── roseum_subroseum/
        └── blast_db/
```

The tree groups repeated data and output files by role. Section 5 enumerates the configured genome files and Section 7 enumerates the named analysis artifacts. Genome directories commonly contain a ZIP, package inventories and checksums, and `ncbi_dataset/data/<accession>/` with genome FASTA, GenBank, GFF and protein FASTA where supplied. Several genomes also have flat assembly-prefixed files. The long aureirubrum directory holds the flat files used by analyses, while the short-key directory holds a downloaded package. The subroseum directory contains both `GCA_041438065.1` and `GCF_900188345.1` slots. Directory presence alone does not select an assembly.

| Source file | Purpose |
|---|---|
| `scripts/run_blastp.sh` | Shared single-query protein BLAST runner with local database reuse. |
| `scripts/blastp/BldD-find.sh` | Standalone search of the Roseum proteome with the *A. missouriensis* BldD reference. |
| `scripts/blastp/comp.py` | Standalone comparison of the plasmid SALP against seven Ssg-family queries using existing hit TSVs. |
| `scripts/blastp/rev_salp-find.sh` | Standalone searches of the Coelicolor proteome with Roseum chromosome and plasmid SALPs. |
| `scripts/blastp/salp-find.sh` | Builds a combined seven-proteome database and searches it with SsgA–SsgG. |
| `scripts/bldc_salp_comparison/extract_queries.py` | Writes the four named BldC and SALP query FASTAs from the Roseum proteome. |
| `scripts/bldc_salp_comparison/search.py` | Searches each configured target proteome with the four queries and records assembly provenance. |
| `scripts/bldc_salp_comparison/results_processing.py` | Validates assembly labels and attaches every matching annotated CDS position to each hit. |
| `scripts/bldc_salp_comparison/find_pairs.py` | Builds same-record pairs between BldC and SALP candidate loci and calculates their separation. |
| `scripts/download_data/download_genomes.py` | Iterates metadata genome entries with an accession and invokes the Bash downloader. |
| `scripts/download_data/download_genomes.sh` | Downloads and unpacks one NCBI Datasets genome package. |
| `scripts/download_data/download_ref_proteins_data.sh` | Downloads accession-based references or extracts proteins from a BLAST database. |
| `scripts/download_data/download_salp_proteins.py` | Retrieves SsgA–SsgG by Coelicolor locus-tag searches against UniProt. |
| `scripts/find_homologs/find_homologs.py` | Drives forward BLAST from metadata-defined reference FASTAs and target proteomes. |
| `scripts/find_homologs/process_blastp_res.py` | Collects forward HSPs and assigns one rank per subject. Provides shared parsing and ranking functions. |
| `scripts/find_homologs/rec_blast.py` | Searches the reference-organism proteome with each unique Roseum forward candidate. |
| `scripts/find_homologs/filter_reciprocal_hits.py` | Ranks reverse hits and keeps alignments to the designated reference sequence or locus. |
| `scripts/find_homologs/classify_reciprocal_hits.py` | Joins forward and reciprocal ranks, flags rank-1 pairs and exports a top-three summary. |
| `scripts/genomic_contexts_comp/genome_to_cds_context.py` | Extracts target-centered CDS windows from GenBank and writes neighborhood JSON and FASTA. |
| `scripts/genomic_contexts_comp/all-vs-all_blast.sh` | Builds a mode-specific protein database and aligns the neighborhood FASTA against itself. |
| `scripts/genomic_contexts_comp/tsv_processing.py` | Removes exact self-hits and converts the mode-specific TSV to CSV. |
| `scripts/genomic_contexts_comp/plot_build.py` | Generates mode-specific sequence-neighborhood comparisons as SVG and interactive HTML. |
| `tests/test_stage1.py` | Four small unit tests for proximity provenance, query families, ranking and reciprocal reruns. |
| `config/metadata.json` | Maps genome keys to assemblies and files, reference keys to sequences, and analysis keys to queries and targets. |
| `README.md`, `requirements.txt`, `.gitignore` | README is empty. Requirements list unpinned `requests`, `pandas`, `biopython`, `pydantic`, and `pygenomeviz`. Ignore rules cover `data/`, `.venv`, and Python cache directories. |

`data/reference_proteins/` contains the reference FASTAs listed in Section 5, plus SsgA–SsgG from the locus-tag workflow and local `S_roseum_SALP.faa` and `ssgA.fasta` files whose producers are not established by the current code. `data/blast_db/` contains derived databases. `results/` contains derived intermediates, tables and figures. The standalone `scripts/blastp/` workflows remain executable and produce their own outputs. Their lack of a caller in the main workflow does not establish that they are obsolete. Git internals, installed third-party source under `.venv/`, local tool configuration directories and bytecode caches are outside the first-party source inventory.

## 2. Shared schemas and coordinate conventions

| Record | Exact fields or semantics |
|---|---|
| Shared protein BLAST TSV | Nine headerless fields in order `qseqid,sseqid,pident,length,qlen,slen,qcovhsp,evalue,bitscore`. The standalone BLAST scripts use `qcovs` in column 7 instead. |
| Forward and reciprocal common CSV fields | `protein,query_id,subject_id,percent_identity,alignment_length,query_length,subject_length,query_coverage,e_value,bit_score`. Forward adds `ref_organism,forward_rank`. Reciprocal raw adds `organism`, and reference-only reciprocal adds `hit_position`. Classification adds `reciprocal_rank,RBH` to forward columns. |
| Proximity search CSV | Common CSV fields followed by `organism,assembly_accession`. Position CSV appends `record_id,locus_tag,cds_index,start,end,strand`. |
| Proximity pair CSV | `organism,assembly_accession,record_id,bldc_id,salp_id,bldc_locus_tag,salp_locus_tag,bldc_cds_index,salp_cds_index,cds_between,nt_between,same_strand`. |
| Neighborhood JSON | Array of row objects with `Organism,protein_id,locus_tag,Gene(annotation),position count from target cds,strand,replicon,start,end,Region`. Paired Roseum–subroseum adds `comparison_target`, either empty, `BldC-like` or `SALP`. |
| Neighborhood FASTA | One sequence per exported protein-bearing CDS, with ID `<normalized_region>__<protein_id>__<locus_tag>`. Regions replace spaces with underscores and remove periods. Long aureirubrum name is shortened to `S_aureirubrum`. CDSs lacking a protein ID remain in JSON and are omitted from FASTA. |
| Neighborhood BLAST TSV/CSV | Eight fields `qseqid,sseqid,pident,length,qlen,slen,evalue,bitscore`. TSV is headerless. Processed CSV has numbered headers `0`–`7`. Plotter substitutes semantic names. |

Neighborhood JSON coordinates are **0-based, end-exclusive** and negative CDS offsets precede the anchor in genomic coordinate order, irrespective of transcription strand. Proximity position coordinates are **1-based, inclusive**, with `start = int(feature.location.start) + 1` and `end = int(feature.location.end)`. Proximity `cds_index` is the 0-based index of every annotated CDS on the record after sorting by start, including CDSs without protein IDs. Strand in proximity is Biopython’s numeric strand or missing, while neighborhoods serialize `+`, `-`, `?`, or `.`. Plot x-coordinates are target-centered, potentially reflected and shifted display coordinates. CSV `query_coverage` for the shared runner is BLAST’s per-HSP query coverage, unlike the separately calculated plot coverage proxy.

## 3. Complete function inventory

Paths and line numbers refer to the current source, not historical versions. Unless stated otherwise, functions with side effects return `None` and accept no optional arguments beyond those listed.

### Genome and protein acquisition

- **`download_genomes(metadata: dict)`** · `scripts/download_data/download_genomes.py:10`. Main-only driver. Reads `metadata.get("genomes", {})`, iterates in JSON order, skips entries without a truthy `assembly_accession`, and calls Bash with absolute helper path, `data/<genome key>`, accession, and `<key>.zip`. Uses `subprocess.run(check=True)`, so one failed command stops the loop. It does not consult the `files` mapping.
- **`cleanup()`** · `scripts/download_data/download_ref_proteins_data.sh:15`. EXIT trap using global `MANIFEST` and `TEMP_OUTPUT`. Removes the manifest and any currently assigned partial file with `rm -f`, including on a failed transfer.
- **`validate_fasta(file)`** · `scripts/download_data/download_ref_proteins_data.sh:51`. Takes the first positional argument as a path. Requires a nonempty file and at least one line beginning with `>`. On failure prints the path and exits the script with status 1. Both download and database extraction use it before moving the partial file into place. It does not validate the accession, sequence or record count.
- **`download_uniprot(name: str, locus_tag: str)`** · `scripts/download_data/download_salp_proteins.py:20`. Requests UniProt search with `gene_exact:<locus_tag> AND organism_id:100226`, FASTA format, size 10, and 30-second timeout. HTTP errors raise. Strips outer whitespace and counts FASTA headers. Zero or multiple records produce a message and no write. Exactly one rewrites `data/reference_proteins/<name>.faa` with a terminal newline. Called by the module-level SsgA–G loop. Its SsgB destination overlaps the metadata-driven downloader.

### Forward and reciprocal homolog identification

- **`blastp(metadata: dict)`** · `scripts/find_homologs/find_homologs.py:10`. Walks `analyses.developmental_regulators`. Resolves each `reference` to a reference FASTA and each `targets[].genome` to a proteome. Prints progress and delegates each requested search to `find_homologs()`. It does not use `flank_cds`.
- **`find_homologs(ref_protein_name: str, ref_protein_path: str, target_name: str, target_proteome_path: str)`** · `scripts/find_homologs/find_homologs.py:22`. Reference name and target key determine `results/blastp_res/<reference>_<target>_homologs.txt`; the two path parameters resolve against the project root. Calls `bash scripts/run_blastp.sh QUERY OUTPUT PROTEOME DB` with database prefix `data/blast_db/<target>` and checked exit status. Search uses protein BLAST at E-value threshold `1e-5`; raw qualifying HSPs are retained. The next stage expects the reference key to equal the analysis key and the target to be `S_roseum`.
- **`process_blastp_results(metadata: dict)`** · `scripts/find_homologs/process_blastp_res.py:10`. Writes the forward CSV header and parses each analysis key’s `<protein>_S_roseum_homologs.txt` via `blastp_file_processing()`. Sets `ref_organism` from the reference mapping using the analysis key. Reads the CSV back and rewrites it using `rank_hits(df, ["protein", "query_id"], "forward_rank")`. A failure before the second write can leave a partly populated unranked table.
- **`rank_hits(df: pd.DataFrame, query_columns: list[str], rank_column: str) -> pd.DataFrame`** · `scripts/find_homologs/process_blastp_res.py:24`. Requires the requested query-group columns and `subject_id,bit_score,e_value`. Copies the frame, strips a complete `ref|...|` subject wrapper, sorts query groups ascending, bit score descending, E-value ascending, then subject ID ascending. Keeps the first row per group and subject. Identical sort keys retain input order. Assigns 1-based ranks within groups. It uses a representative HSP, with no merging of spans or tie-sharing between subjects. Forward processing and final classification group by protein and query. Reciprocal filtering additionally groups by organism. No direct file writes.
- **`blastp_file_processing(protein: str, blastp_file: TextIO, output_file: TextIO, organism: str)`** · `scripts/find_homologs/process_blastp_res.py:38`. Splits every line into nine required tab-separated fields and writes the corresponding comma-separated line, prefixed with the analysis protein and suffixed with the caller-supplied organism. No header, quoting, filtering or ID normalization. Forward caller uses a reference organism field, reciprocal caller uses the searched organism field. Incorrect field counts raise.
- **`make_fasta(data_path: Path, temp_dir: Path, protein_id: str, protein_name: str)`** · `scripts/find_homologs/rec_blast.py:13`. Streams the supplied protein FASTA. On the first exact bare or `ref|...|` match, writes that record to `<temp_dir>/<protein_name>_<protein_id>.fasta` and returns. If absent, raises with accession and path. It does not resolve genomic loci or enumerate duplicate records.
- **`rec_blast(blast_res: TextIO, metadata: dict)`** · `scripts/find_homologs/rec_blast.py:21`. Reads the forward CSV with `DictReader`, requiring `protein,subject_id,ref_organism`. Normalizes a possible RefSeq wrapper, skips repeated `(protein, subject_id, ref_organism)`, extracts each sequence from the configured `S_roseum` proteome with `make_fasta()`, then invokes the shared Bash runner against `data/blast_db/<ref_organism>` using that organism’s proteome. Parses all reverse HSPs with `blastp_file_processing()`. Writes one header and all rows to a temporary file inside `results/reciprocal_blast/`; replaces `processed_reciprocal_blast_results.csv` after the run succeeds. The temporary directory is cleaned on exit. Failure before replacement preserves the previous result. This function accepts ranked forward input with additional columns.
- **`normalize_id(protein_id: str) -> str`** · `scripts/find_homologs/filter_reciprocal_hits.py:14`. Keeps the suffix after the last `__` and strips leading `ref|` and trailing `|`. Retains accession versions. Called on reciprocal queries, subjects and reference IDs. It is an ID-format transformation, independent of sequence or annotation.
- **`find_reference_ids(protein: str) -> set[str]`** · `scripts/find_homologs/filter_reciprocal_hits.py:17`. Uses module-level metadata. With a configured locus tag, scans the reference organism’s GenBank CDSs for the first matching current or old tag, then returns its normalized protein accession as a singleton. Missing locus raises, and a matched feature without a protein accession can fail. Without a locus tag, parses exactly one reference FASTA record, removes a terminal stop character for comparison, and collects every matching reference-proteome accession by exact amino-acid sequence. No match raises. Used by reciprocal filtering, including sequence-based lookup for SsgB.
- **`select_reference_hits()`** · `scripts/find_homologs/filter_reciprocal_hits.py:62`. Reads raw reverse CSV, normalizes `query_id`, ranks all unique subjects within `protein,query_id,organism`, then resolves the intended reference IDs per protein with `find_reference_ids()`. Keeps only hits to those IDs. A candidate with no recovered reference alignment contributes no reference-hit row. Concatenates selected frames, preserving the empty schema when applicable, and overwrites `results/reciprocal_blast/reference_hits.csv`.

### BldC–SALP proximity

- **`results_to_csv(temp_dir: Path, output_path: Path, assemblies: dict)`** · `scripts/bldc_salp_comparison/search.py:8`. Creates the destination parent, overwrites the search CSV, and scans `*_blastp.txt` in the temporary directory. Skips blank and comment lines, uses the BLAST query ID as `protein`, derives organism from the expected filename `<query>_<organism>_blastp.txt`, and appends the accession from `assemblies[organism]`. Retains raw HSPs and uses the schema in Section 2. Output order follows the glob and row order. The position stage consumes this file.
- **`search(metadata: dict, output_path: Path)`** · `scripts/bldc_salp_comparison/search.py:27`. Iterates configured `target_genomes` and `queries`, requires each target’s metadata and assembly accession, and uses the configured proteome. Calls `scripts/run_blastp.sh` with the pre-extracted `queries/<query>.faa`. Uses one temporary DB prefix per target, reused within the run but isolated from historical project databases. Each query writes one temporary TSV. Checked subprocess failure stops execution before aggregation. Calls `results_to_csv()` with the accession map after all searches.
- **`process_positions(metadata: dict, input_file: Path, output_file: Path)`** · `scripts/bldc_salp_comparison/results_processing.py:10`. Reads search rows as dictionaries. Requires an `assembly_accession` column and checks every hit’s label against `metadata["genomes"][organism]["assembly_accession"]` before annotation lookup. For each represented organism, reads the configured GenBank file, sorts all CDS features by start separately per record, and maps each protein accession to a list of positions. Position fields are record ID, locus tag or empty string, 0-based CDS index, 1-based inclusive nucleotide start/end, and numeric strand. Removes a possible RefSeq wrapper from each hit ID, expands the row to every annotated match, and collects unmatched IDs with organism and assembly. Any unmatched ID raises before output is written. On success rewrites the position CSV, preserving all input columns and appending the five position fields. It trusts the input files at the configured paths; the label check does not hash or authenticate file contents.
- **`find_pairs(hits: pd.DataFrame) -> pd.DataFrame`** · `scripts/bldc_salp_comparison/find_pairs.py:10`. Accepts the position schema. Maps `BldC_chr,BldC_pl` to BldC and `SALP_chr,SALP_pl` to SALP. Unknown or missing query labels raise before grouping. Collapses repeated HSPs and repeated query matches by organism, assembly, record, CDS index and family. Enumerates all BldC × SALP combinations within each organism/assembly/record group. For each pair, sorts the two loci by nucleotide start, reports absolute CDS index difference minus one and `right.start - left.end - 1` nucleotides, and marks strand equality. Opposite-strand pairs remain. Negative nucleotide distance can describe overlap for ordinary intervals. Separate contigs and assemblies are never paired, and circular origin crossing is not calculated. There is no maximum distance, self-locus exclusion, identity cutoff or coverage cutoff at this step. Returns the fixed pair schema sorted by organism and CDS separation, including a header on empty output. The main block writes the result, while the function itself has no file side effects.

### Neighborhood extraction and synteny rendering

- **`genome_to_cds_context(organism: organism_with_target, flank: int) -> pd.DataFrame`** · `scripts/genomic_contexts_comp/genome_to_cds_context.py:18`. The Pydantic input has `organism: str, fasta_path: Path, target_id: str, genbank_path: Path`. It builds a FASTA record-ID dictionary and uses membership to decide which GenBank records to inspect. GenBank supplies sequences and annotations. On each eligible record, it keeps all CDSs, extracting the first protein ID and locus tag, product or gene name, outer location bounds and strand. It sorts by genomic start and selects the first CDS whose protein ID or locus tag equals the target. For a circular record it wraps modulo CDS count and requires at least `2*flank+1` CDSs. For a linear record it requires complete flanks on both sides or raises. It checks the span from first selected start to last selected end, split at the origin if needed, for 10 consecutive Ns or any overlapping `assembly_gap`. A gap raises. It emits one row per selected CDS with offsets from `-flank` through `+flank` and returns immediately. No target raises. It does not verify sequence equality between the FASTA and GenBank, disambiguate repeated targets, reverse the row order by strand, or preserve compound-location parts.
- **`for_blast_proteins(organisms: dict) -> pd.DataFrame`** · `scripts/genomic_contexts_comp/genome_to_cds_context.py:152`. Takes an ordered mapping from display/region key to input model, calls extraction with hardcoded flank **10**, adds `Region`, reports progress, and concatenates rows with a new integer index. A failure from any region stops the run. Used by all four modes.
- **`proteins_to_fasta(pr_table: pd.DataFrame, files_paths: dict, base_dir: Path, *, output: Path | None = None)`** · `scripts/genomic_contexts_comp/genome_to_cds_context.py:166`. Groups neighborhood rows by `Organism`, reads the corresponding configured proteome path under `base_dir`, and indexes sequences after removing a leading `ref|` and ending `|`. A repeated FASTA ID would take the last entry in the dictionary. Skips rows without protein IDs with a message, raises on missing annotated IDs, and creates a uniquely intended region/protein/locus FASTA ID as in Section 2. Uses proteome sequences rather than translating local GenBank sequence. Creates output parent and overwrites the FASTA. The default is `base_dir/results/neighborhoods.faa`; the main block passes a mode-specific target.
- **`draw_synteny(regions, filename, *, bldc=False, bldc_seven=False, roseum_subroseum=False)`** · `scripts/genomic_contexts_comp/plot_build.py:39`. `regions` is an ordered list of region keys or `None` to take first-occurrence JSON order. `filename` is the output stem. Flags choose result directory and rendering conventions. Detailed execution follows below. Does not write intermediate tables. Overwrites mode-local `<filename>.svg` and `<filename>.html` and returns `None`.
- **`link_coords(gene)`** · `scripts/genomic_contexts_comp/plot_build.py:257`. Nested inside the ribbon loop of `draw_synteny()`. Takes a normalized gene dictionary with `start,end,strand`, adds the closure’s display `shift`, converts to integers, and returns `(start,end)` on plotted strand +1 or `(end,start)` otherwise. Called on both ends of each plotted ribbon to encode relative orientation for pyGenomeViz.

#### Exact plotting procedure

1. Read the selected mode’s `neighborhoods.json` into a DataFrame and its hit CSV with explicit column names. Keep HSPs with `length/qlen >= 0.7`, `length/slen >= 0.7`, and `evalue <= 1e-5`. Alignment columns are used as a coverage proxy and can include gaps. The two percentages are not coordinate-span coverage.
2. Extract locus tags from the last `__` field. Canonicalize each hit as an unordered locus pair, sort by descending bit score, and keep one row per pair. Shared locus tags can collide, including across regions. These are local similarities and there is no reciprocal-orthology test in the plot.
3. Pick the reference region. Default is `S. roseum chromosome`; ordinary BldC and Roseum–subroseum use the first plotted region; seven-organism BldC explicitly uses `Sro_chr1`. For each region, center on the midpoint of the offset-zero CDS. Unwrap the named Roseum plasmid regions by subtracting or adding 28,204 bp when the signed CDS offset and coordinate order show an origin crossing. If the anchor’s strand is reverse, reflect coordinates and flip all arrow strands so the anchor points right. The plotted strand maps everything other than `+` to reverse before the optional reflection.
4. Save normalized coordinates keyed by locus tag. Assign a fixed eight-color palette to reference CDS offsets 0 through 7 in genomic order. Transfer colors by the highest-bit-score hit to an already reference-colored locus, collecting assignments before applying them. Python tuple maximum also compares the color string if bit scores tie. This can color multiple paralogs or use hits from within the same region. It is neither a clustering algorithm nor a one-to-one gene-family assignment.
5. Filter to plotted regions and choose one coordinate width from all plotted genes with 200 bp padding at either end. Default labels the center `SsgB-like` or `SALP` by region and highlights nearby annotations containing `bldc` in orange. BldC panels label centers `BldC`. Roseum–subroseum displays human-readable track labels while retaining short internal keys, and uses `comparison_target` to label BldC-like and SALP, painting SALP orange.
6. Draw ribbons only for eligible hits with both endpoints selected on **different, adjacent** tracks. Track order consequently changes visibility, and in modes with a first-track reference it can also change the reference unless the calling code passes the same first region. Ribbons span whole CDS arrows, rather than HSP coordinates. They use gray or inverted red, `alpha=0.45`, curved shapes and percent-identity intensity on a 25–100 scale. There is no explicit 25% identity filter. The installed pyGenomeViz rejects interpolation values outside the specified bounds.
7. Render figure and legend. Only the default plasmid comparison includes the `Predicted operon` bracket, spanning the minimum and maximum normalized coordinates of the hardcoded 11 locus tags at lines 320–333. It tests no promoter, expression or operon model. Save tight-bounding-box SVG and HTML using the rendered figure.

### Test functions and nested helpers

All are in `tests/test_stage1.py`. The test module imports production functions after adding their source directories to `sys.path`, and can run through `unittest.main()` or discovery.

| Function and line | Inputs, behavior and assertions |
|---|---|
| `Stage1Tests.setUp(self)`, line 28 | Creates one temporary directory per test, registers cleanup and stores its `Path` as `self.directory`. Returns implicitly. |
| `Stage1Tests.test_configured_subroseum_positions_and_query_families(self)`, line 33 | Uses project metadata and a synthetic GenBank record with four CDSs. Runs `process_positions()` and `find_pairs()` for chromosome and plasmid query label groups independently. Asserts one pair per group, expected assembly, record and locus tags, and two intervening CDSs. Also checks rejection of an unknown label, absence of cross-assembly pairs, rejection of mismatched input accession, and an unmatched-ID error that leaves the previous temporary output intact. This is a biological-shaped fixture, with synthetic sequences and coordinates. |
| `write_hits(assembly, missing=None)`, line 55 | Nested helper in the preceding test. Rewrites a temporary CSV using the metadata query names. Adds the supplied assembly to every row, and writes a RefSeq-wrapped target ID or the supplied unmatched ID. |
| `Stage1Tests.test_search_records_assembly_and_uses_a_fresh_database(self)`, line 95 | Narrows the in-memory config to subroseum and `SALP_chr`. Mocks `search.subprocess.run`, calls `search()` and checks the output accession. The data path and temporary DB behavior are tested with actual metadata and no real search. |
| `mock_blast(command, check)`, line 103 | Nested mock for that test. Expects the subprocess argument list and checked-execution parameter. Asserts configured proteome path and a database in the TSV’s temporary directory, then writes one nine-field synthetic HSP. |
| `Stage1Tests.test_hsp_ranking(self)`, line 114 | Passes synthetic duplicate subjects, wrapped and bare IDs, competing bit scores and E-values, and tied subject scores to `rank_hits()`. Checks both forward and reverse grouping, one record per subject, ranks 1 and 2, and selection of the lower E-value when bit scores tie. This is a ranking edge case using fabricated alignments. |
| `Stage1Tests.test_reciprocal_rerun_replaces_output(self)`, line 130 | Creates a minimal proteome, passes two representations of one subject, and invokes `rec_blast()` twice under mocks. Asserts one search per run and byte-identical single-row output after the second run. Exercises real FASTA parsing and the file lifecycle with mocked BLAST. |
| `mock_blast(command, check)`, line 143 | Nested mock for the rerun test. Writes one fixed HSP to the subprocess output argument. It returns implicitly and invokes no external program. |

## 4. Executable entry points and workflows

Python commands below assume an interpreter with the required packages. The examples use project-relative script names for convenience. Python entry points derive the project root using `Path(__file__).resolve().parents[2]` where they need it. Shell scripts which set `BASE_DIR` derive it from their own path. The two positional Bash helpers use their arguments as given, so relative input and output arguments depend on the caller’s working directory. Subprocess calls from Python pass absolute paths and ordinarily inherit the environment and working directory. No first-party program reads custom environment variables. `PATH` supplies commands; Matplotlib can honor standard settings such as `MPLBACKEND=Agg` for a headless run. The scripts use the shell, Python dependencies, BLAST+, NCBI Datasets, unzip, curl, and standard shell utilities as noted below.

### A. Genome and reference inputs

```bash
python scripts/download_data/download_genomes.py
bash scripts/download_data/download_genomes.sh data/S_subroseum GCF_900188345.1 S_subroseum.zip
bash scripts/download_data/download_ref_proteins_data.sh
python scripts/download_data/download_salp_proteins.py
```

- **`download_genomes.py`** loads metadata at import time and calls `download_genomes()` in its main block. No CLI flags are parsed. The current checkout has no root-level `scripts/download_genomes.sh` or organism-specific wrapper. The metadata driver always selects all entries with an accession.
- **`download_genomes.sh`** takes three positional arguments: destination directory, versioned accession and ZIP filename. Creates the destination, calls `datasets download genome accession "$ASSEMBLY" --include genome,protein,gff3,gbff --filename "$DATA_DIR/$FILE_NAME"`, then runs `unzip -o ... -d "$DATA_DIR"`. Leaves the ZIP, and extraction can replace existing files. Existing ZIP handling depends on the Datasets CLI. The Bash helper uses strict mode and stops if a required command or argument fails. Neither selection flags, force protection nor dry-run are implemented in this snapshot.
- **Current path compatibility.** The downloader writes the native nested layout. This supplies configured nested files where metadata uses that layout and NCBI supplies the named members. It does not create flat GenBank/proteome aliases or the long aureirubrum directory. Current local flat files therefore make some workflows runnable that a fresh download alone would not reconstruct.
- **`download_ref_proteins_data.sh`** takes no parsed flags. Creates `data/reference_proteins/` and a temporary TSV manifest. The embedded Python reads `reference_proteins` first and `extracted_proteins` second. Downloads use `curl -fL --retry 3`; UniProt endpoints are built from accessions, and NCBI uses protein EFetch with FASTA/text and URL-encoded accession or UID. Extraction checks `blastdbcmd -info`, then retrieves `ref|<protein_id>|` with `blastdbcmd`. Writes `<output>.partial`, checks it using `validate_fasta()`, then moves it over the output. Any unsupported database, failed command or invalid FASTA stops execution and the EXIT trap cleans the temporary files. Successful earlier entries remain written even if a later record fails. The script does not use metadata’s `fasta_url` and assumes the extracted-protein DB already exists.
- **`download_salp_proteins.py`** runs at module level, including on import. Takes no parsed arguments. Creates the reference folder and calls `download_uniprot()` for SsgA `SCO3926`, SsgB `SCO1541`, SsgC `SCO7289`, SsgD `SCO6722`, SsgE `SCO3158`, SsgF `SCO7175` and SsgG `SCO2924`. HTTP errors abort the loop, while unexpected FASTA record counts only skip that record. No metadata is read.

### B. Forward and reciprocal homolog identification

```bash
python scripts/find_homologs/find_homologs.py
python scripts/find_homologs/process_blastp_res.py
python scripts/find_homologs/rec_blast.py
python scripts/find_homologs/filter_reciprocal_hits.py
python scripts/find_homologs/classify_reciprocal_hits.py
# Shared runner syntax, with caller-selected paths
bash scripts/run_blastp.sh QUERY.faa OUTPUT.tsv PROTEOME.faa DB_PREFIX
```

1. **Forward search.** `find_homologs.py` loads metadata at import and runs `blastp()` only as main. Resolves reference protein FASTAs, searches Roseum with the ten configured regulator references, and writes one headerless hit file per reference/target. The shared Bash helper takes four positional arguments and no parsed flags. It creates output/DB parents, builds a protein database using `makeblastdb -dbtype prot` when `DB.pin` is missing or older than the proteome, and runs BLASTP with `-evalue 1e-5 -outfmt "6 qseqid sseqid pident length qlen slen qcovhsp evalue bitscore"`. No explicit identity, coverage, HSP-count, target-count, scoring-matrix or masking overrides are passed. Search outputs are written to the supplied path. A timestamp does not verify database contents. Strict shell mode and checked Python subprocess calls propagate failures.
2. **Forward processing.** `process_blastp_res.py` loads metadata only as main. Collects the ten expected Roseum hit files, uses `blastp_file_processing()` and `rank_hits()`, and writes `processed_blastp_results.csv`. The original raw TSVs remain unchanged. Candidate rows represent distinct subject accessions with at least one reported HSP at the search threshold, after representative-HSP selection.
3. **Reverse search.** `rec_blast.py` reads the processed CSV and loads metadata as main. Each candidate is sought in the whole Roseum proteome and searched against the original reference organism’s whole proteome. Writes fresh `processed_reciprocal_blast_results.csv` using the temporary replacement behavior in Section 3. No forward rank cutoff limits this search.
4. **Return to reference.** `filter_reciprocal_hits.py` loads metadata at import time, runs `select_reference_hits()` as main, and writes only reverse alignments to the biologically designated reference IDs after ranking against all reported reverse subjects.
5. **Classification.** `classify_reciprocal_hits.py` executes at module level. Reads forward and reference-hit CSVs, recomputes forward ranks with `rank_hits()`, renames reverse `query_id` to forward `subject_id`, and takes the minimum reverse hit position if several reference IDs qualify. Left-merges on `protein,subject_id` with a one-to-one validation. `RBH` is true exactly when both ranks equal 1; missing return hits remain with a missing reciprocal rank. Overwrites the full orthology-candidate table and a summary limited to ranks 1–3, sorted by protein then rank.
6. **Chromosome and plasmid distinction.** The homolog CSVs do not attach genomic coordinates or replicon names. The distinction in this project comes from known accession/locus mappings and the independent neighborhood and SALP analyses. In the saved summary the chromosomal SsgB-like `WP_012892610.1` is forward rank 1 and marked RBH. The plasmid `WP_012895742.1` is rank 2 and is not marked RBH. Similarity and an RBH heuristic support candidate relationships, with no experimental function or gene-tree inference.

None of the five Python entry points parses command-line options. The latter stages are specific to the current single Roseum target and matching analysis/reference labels. Separate targets would require downstream handling beyond the configurable forward search.

### C–E. CDS neighborhoods, all-vs-all BLAST and synteny

```bash
python scripts/genomic_contexts_comp/genome_to_cds_context.py --roseum-subroseum
bash scripts/genomic_contexts_comp/all-vs-all_blast.sh --roseum-subroseum
python scripts/genomic_contexts_comp/tsv_processing.py --roseum-subroseum
python scripts/genomic_contexts_comp/plot_build.py --roseum-subroseum
```

Use the **same selector for all four stages**. Omit it everywhere for default, or use `--bldc` or `--bldc-seven` everywhere. The Python main blocks implement mutually exclusive flags and normal argparse help. Bash accepts no arguments or exactly one of the three named selectors, otherwise prints usage and exits 2. There are no independent flank-size or threshold options.

1. `genome_to_cds_context.py` defines panel models and paths at module level. Its main block selects a panel, uses `for_blast_proteins()` and `proteins_to_fasta()`, and overwrites mode-local FASTA and JSON. For the two-region mode it reads metadata, verifies the expected replicon after extraction and checks SALP membership, and labels matching target rows before exporting. Other modes use hardcoded paths with BldC variants made using Pydantic `model_copy(update=...)`.
2. `all-vs-all_blast.sh` always builds a local protein database with `makeblastdb -dbtype prot -parse_seqids` from the exact neighborhood FASTA. Queries that FASTA against the database with `-evalue 1e-5` and the eight-field schema. All neighborhood proteins, across and within regions, can be compared, including self. The default DB prefix is `data/blast_db/neighborhoods_db`; other modes use `<mode results>/blast_db/neighborhoods_db`. Database and hit output are regenerated. Very long or duplicate exported FASTA identifiers can fail at database creation.
3. `tsv_processing.py` runs only as main. Selects result directory, reads a headerless TSV, normalizes exact `ref|...|` wrappers in temporary comparison series, and drops rows with identical query and subject IDs. It retains original ID strings in the overwritten CSV. It does not remove reverse duplicates, collapse HSPs or apply a coverage filter. An empty input can raise Pandas’ empty-data error.
4. `plot_build.py` runs only as main for CLI use. Calls `draw_synteny()` using the selected regions and filename. Reads the mode’s JSON/CSV and generates figures using the procedure in Section 3. The four modes share code but select separate data, except default’s two figures intentionally share the same default extraction and hit tables.

#### All mode inputs and anchors

| Mode and result path | Input anchors and plot behavior |
|---|---|
| Default, `results/` | Eight neighborhoods. Roseum chromosome `WP_012892610.1`, Roseum plasmid `WP_012895742.1`, Coelicolor `WP_004002642.1`, *A. missouriensis* `WP_014446635.1`, vulgare `WP_184547867.1`, aureirubrum `WP_347627298.1`, fragile `WP_012892610.1`, *F. alni* `WP_009739629.1`. Chromosome tracks are plotted in order Roseum chromosome, vulgare, fragile, aureirubrum, Coelicolor, *F. alni*, *A. missouriensis*. Plasmid comparison plots Roseum chromosome then plasmid with the manual bracket. Outputs `chromosome_synteny` and `plasmid_comparison`. |
| `--bldc`, `results/bldc/` | `Sco_chr` `WP_003949541.1`, `Sro_chr1` `WP_012895355.1`, `Sro_chr2` `WP_012887349.1`, `Sro_pl` `WP_043658718.1`, in that extraction and plot order. Coelicolor is the reference. Output stem `bldc_synteny`. |
| `--bldc-seven`, `results/bldc_seven/` | Uses Coelicolor, Roseum chromosome locus 1 and plasmid, plus vulgare, fragile and aureirubrum each with `WP_013133571.1`, *F. alni* `WP_009741343.1`, and *A. missouriensis* `WP_014687221.1`. Seven organisms yield eight tracks. Plot order is `Sro_pl,Sco_chr,Sau_chr,Sfr_chr,Sro_chr1,Svu_chr,Ami_chr,Fal_chr`. Color reference is `Sro_chr1`. Output stem `bldc_seven_synteny`. |
| `--roseum-subroseum`, `results/roseum_subroseum/` | `Sro_pl` on `NC_013596.1`, BldC-like `WP_043658718.1`, SALP `WP_012895742.1`; `Ssu_chr` on `NZ_FZOD01000078.1`, BldC-like `WP_245878899.1`, SALP `WP_089212943.1`. Both windows center on BldC-like. The Roseum plasmid comes first and supplies reference colors. The second track is labeled *S. subroseum* CGMCC 4.2132. Output stem `roseum_subroseum_synteny`. |

A scaffold or contig window can be used if the target has ten annotated flanking CDSs on both sides and passes the gap checks. A failed window does not imply the target is biologically absent. The strand-normalized figure supports comparison of local arrangement and sequence similarity. It does not align entire genomes or infer syntenic blocks automatically.

### F. BldC–SALP gene proximity

```bash
python scripts/bldc_salp_comparison/extract_queries.py
python scripts/bldc_salp_comparison/search.py
python scripts/bldc_salp_comparison/results_processing.py
python scripts/bldc_salp_comparison/find_pairs.py
```

- **Query extraction.** `extract_queries.py` runs at module level. Loads metadata, reads the configured Roseum proteome, and indexes sequences by bare ID or the second field of a `ref|` ID. For each of `BldC_chr=WP_012895355.1`, `BldC_pl=WP_043658718.1`, `SALP_chr=WP_012892610.1` and `SALP_pl=WP_012895742.1`, writes a one-record FASTA named by the query key, with the accession in the description, under `results/bldc_salp_comparison/queries/`. Missing a query accession raises. Output files written before a failure remain.
- **Search.** `search.py` loads metadata in its main block and calls `search()`, which uses the shared Bash runner for each query against each of the nine target assemblies listed in Section 5. All reported HSPs are recorded with assembly labels. No coverage or identity gate is applied beyond the BLASTP E-value threshold. Running search by itself uses the FASTAs already in `queries/`; changing a query accession in metadata requires rerunning extraction.
- **Position mapping.** `results_processing.py` loads metadata as main and calls `process_positions()`. It validates each assembly label and uses the matching configured GenBank file. Multiple loci sharing a protein accession expand to multiple records. Missing assembly provenance, wrong assembly labels, unknown organism keys or unmatched protein IDs stop the stage before writing positions.
- **Pairing.** `find_pairs.py` defines its fixed input and output paths at module level. As main it reads `hit_positions.csv`, calls `find_pairs()` and rewrites `gene_pairs.csv`. The table shows all same-record cross-family pairings and their separation. There is no proximity threshold, no strand filter and no operon check. These candidates derive from four similarity queries and feasible annotation joins. They do not measure absence on fragmented assemblies or infer cotranscription.
- All four scripts take no parsed options. The whole-proteome proximity path does not feed the two-region synteny panel. That panel takes its target IDs directly from the extraction script and reads the configured genome files.

### G. Standalone SALP/BldD workflows

```bash
bash scripts/blastp/salp-find.sh
python scripts/blastp/comp.py
bash scripts/blastp/rev_salp-find.sh
bash scripts/blastp/BldD-find.sh
```

| Executable | Actual input, execution and outputs |
|---|---|
| `salp-find.sh` | Takes no parsed flags. Checks seven hardcoded flat proteomes for nonempty files. The panel is *A. missouriensis*, *F. alni*, Coelicolor, Fragile, Roseum, Vulgare and Aureirubrum. Pipes all proteins through AWK to prefix the parent directory name and `__` to each normalized protein ID. Builds `data/blast_db/comparative_proteins` with parsed IDs from stdin. Runs BLASTP with E-value `1e-5` and the nine-field `qcovs` schema against that combined database for SsgA–SsgG. Each reference must exist. Writes `results/developmental_regulators/<query>_hits.tsv`. Combined-database E-values apply to that search space. Missing files and failed commands stop the script. |
| `comp.py` | Runs at module level with no CLI parsing. Reads all seven Ssg hit TSVs against a fixed schema. Keeps subjects containing literal `WP_012895742.1` anywhere in the ID, picks the highest-bit-score row per query, then calculates `score_per_aa=bitscore/qlen`. Sorts descending, prints selected columns and overwrites `SALP_comparison.tsv`. Does not require exact subject identity, additional coverage or reciprocal support. Skips queries without target hits and raises if none have a hit. The output columns are the nine standalone BLAST column names followed by `protein,score_per_aa`. |
| `rev_salp-find.sh` | Takes no parsed flags. Uses `data/reference_proteins/S_roseum_pl_SALP.faa` then `S_roseum_chr_SALP.faa` against the prebuilt `data/blast_db/S_coelicolor_proteins` database. E-value `1e-5`, nine-field `qcovs` schema. Writes `Salp_from_S_roseum_pl_hits.tsv` and `Salp_from_S_roseum_chr_hits.tsv` under `results/developmental_regulators/`. Does not run the main RBH classifier. |
| `BldD-find.sh` | Takes no parsed flags. Uses `BldD_A_missouriensis.faa` against prebuilt `data/blast_db/S_roseum_proteins`. E-value `1e-5`, nine-field `qcovs` schema. Writes `results/developmental_regulators/BldD_hits.tsv`. This is a different query from the Coelicolor BldD reference in the main workflow. |

The three standalone shell scripts create result directories, write fixed output filenames, use strict Bash mode, and stop on failed commands. The database-specific scripts assume the named database already exists. None calls another Python entry point.

## 5. Configuration and input provenance

`config/metadata.json` is the only project analysis configuration file. Its four top-level keys are `genomes`, `reference_proteins`, `analyses`, and `extracted_proteins`. Keys used in filenames and joins are stable project labels. They are separate from taxon names, strain identifiers, assembly accessions, versioned record IDs and protein accessions.

### Genomes

Each entry defines an `assembly_accession` and `files.genome`, `files.genbank`, and `files.proteome`, relative to the project root. Optional `scientific_name`, `strain`, `assembly_level`, and `assembly_url` describe the source and are not selection criteria in the code. Assembly levels below come from the local NCBI package reports. The configured files were observed locally for all 15 entries. The metadata calls vulgare *Sphaerisporangium vulgare*, while its local assembly report calls it *Streptosporangium vulgare* JCM 3028. The accession remains the same.

| Genome key | Versioned assembly | Local strain | Assembly level | Proximity target |
|---|---|---|---|---|
| S_roseum | GCF_000024865.1 | DSM 43021 | Complete Genome | Source of four queries |
| S_coelicolor | GCF_000203835.1 | A3(2) | Complete Genome | No |
| A_missouriensis | GCF_000284295.1 | 431 | Complete Genome | No |
| S_vulgare | GCF_042428775.1 | JCM 3028 | Scaffold | No |
| S_aureirubrum | GCF_042658925.1 | JCM 30346 | Scaffold | No |
| F_alni | GCF_000058485.1 | ACN14a | Complete Genome | No |
| S_canum | GCF_900113865.1 | CGMCC 4.2126 | Scaffold | Yes |
| S_minutum | GCF_002149035.1 | M26 | Scaffold | Yes |
| S_album | GCF_014203795.1 | DSM 43023 | Contig | Yes |
| S_subroseum | GCF_900188345.1 | CGMCC 4.2132 | Scaffold | Yes |
| S_lutulentum | GCF_030811455.1 | DSM 46740 | Contig | Yes |
| S_carneum | GCF_027922005.1 | VKM Ac-2007 | Scaffold | Yes |
| S_fragile | GCF_039534445.1 | JCM 6242 | Scaffold | Yes |
| S_oxazolinicum | GCF_039537505.1 | JCM 17388 | Scaffold | Yes |
| S_amethystogenes | GCF_000721075.1 | NRRL B-2639 | Contig | Yes |

For each row below, join the directory to the named file. For compactness, an assembly prefix in the second column denotes the three files formed by appending `_genomic.fna`, `_genomic.gbff` and `_protein.faa`. Nested rows give the actual FASTA filename plus `genomic.gbff` and `protein.faa`.

| Configured directory | FASTA prefix or filename | Annotation and proteome layout |
|---|---|---|
| `data/S_roseum` | `GCF_000024865.1_ASM2486v1` | Flat prefix convention |
| `data/S_coelicolor` | `GCF_000203835.1_ASM20383v1` | Flat prefix convention |
| `data/A_missouriensis` | `GCF_000284295.1_ASM28429v1` | Flat prefix convention |
| `data/S_vulgare` | `GCF_042428775.1_ASM4242877v1` | Flat prefix convention |
| `data/Sphaerisporangium_aureirubrum` | `GCF_042658925.1_ASM4265892v1` | Flat prefix convention |
| `data/F_alni` | `GCF_000058485.1_ASM5848v1` | Flat prefix convention |
| `data/S_canum/ncbi_dataset/data/GCF_900113865.1` | `GCF_900113865.1_IMG-taxon_2667527412_annotated_assembly_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_minutum/ncbi_dataset/data/GCF_002149035.1` | `GCF_002149035.1_ASM214903v1_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_album/ncbi_dataset/data/GCF_014203795.1` | `GCF_014203795.1_ASM1420379v1_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_subroseum/ncbi_dataset/data/GCF_900188345.1` | `GCF_900188345.1_IMG-taxon_2671180041_annotated_assembly_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_lutulentum/ncbi_dataset/data/GCF_030811455.1` | `GCF_030811455.1_ASM3081145v1_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_carneum/ncbi_dataset/data/GCF_027922005.1` | `GCF_027922005.1_ASM2792200v1_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_fragile/ncbi_dataset/data/GCF_039534445.1` | `GCF_039534445.1_ASM3953444v1_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_oxazolinicum/ncbi_dataset/data/GCF_039537505.1` | `GCF_039537505.1_ASM3953750v1_genomic.fna` | `genomic.gbff`, `protein.faa` |
| `data/S_amethystogenes/ncbi_dataset/data/GCF_000721075.1` | `GCF_000721075.1_ASM72107v1_genomic.fna` | `genomic.gbff`, `protein.faa` |

### Reference and extracted proteins

Each conventional reference specifies `organism`, `accession`, `database` and `fasta`. Most have `url`, `fasta_url` and `literature_url`, which are provenance fields rather than programmatic retrieval endpoints. The reference download shell reads `database`, `accession` and `fasta` and constructs the URL. Forward BLAST uses the FASTA path and reciprocal processing uses organism and optionally `locus_tag`. The eleven reference FASTAs follow `data/reference_proteins/<key>.faa`.

| Key | Organism | Database and accession | Locus tag |
|---|---|---|---|
| SsgB | S_coelicolor | UniProt Q9L268 | Sequence fallback |
| BldD | S_coelicolor | UniProt Q7AKQ8 | SCO1489 |
| BldC | S_coelicolor | UniProt Q9RKJ5 | SCO4091 |
| WhiA | S_coelicolor | UniProt Q9Z515 | SCO1950 |
| WhiB | S_coelicolor | UniProt Q7AKN0 | SCO3034 |
| BldM | S_coelicolor | UniProt Q7AKI8 | SCO4768 |
| BldN | S_coelicolor | UniProt Q9WX11 | SCO3323 |
| AdpA | S_coelicolor | NCBI Protein CAB87229.1 | SCO2792 |
| WhiG | S_coelicolor | UniProt P17211 | SCO5621 |
| WhiI | S_coelicolor | UniProt O69859 | SCO6029 |
| BldD_A_missouriensis | A_missouriensis | NCBI Protein UID 381374621 | Absent |

`extracted_proteins` has `S_roseum_pl_SALP` (`WP_012895742.1`) and `S_roseum_chr_SALP` (`WP_012892610.1`). These records use `protein_id`, `blast_db=data/blast_db/S_roseum_proteins` and `fasta=data/reference_proteins/<key>.faa` in the reference acquisition shell. Their organism, database label and URL document origin. The shell uses the prebuilt DB directly rather than resolving the parent assembly via metadata.

### Analysis controls and hardcoded values

| Metadata field | Effective consumers and constraints |
|---|---|
| `genomes.*.assembly_accession` | Selects assembly for the genome downloader. The proximity search records it and the position step validates it. The download driver selects a directory by key and does not consult the configured file paths. |
| `genomes.*.files` | Forward and reciprocal workflows use proteomes and reciprocal reference lookup may use GenBank. Proximity uses Roseum and target proteomes and target GenBank. Two-region extraction uses all three configured paths. The default and both BldC panels and the standalone comparative SALP shell have hardcoded paths. |
| `analyses.developmental_regulators.*.reference`, `targets[].genome` | Forward BLAST resolves these fields. The ten named analyses are SsgB, BldD, BldC, WhiA, WhiB, BldM, BldN, AdpA, WhiG and WhiI, each pointing to the identically named Coelicolor reference and targeting Roseum. Downstream processing assumes those labels and the Roseum target. |
| `analyses.developmental_regulators.*.flank_cds` | Configured as 10 for all ten but not read by their workflow. Genomic-context extraction independently passes 10. |
| `analyses.bldc_salp_comparison.queries` | Maps four query keys to Roseum proteins for query FASTA creation. Search iterates the keys and reads those FASTAs. Pairing independently maps the same four labels to their hardcoded families. |
| `analyses.bldc_salp_comparison.target_genomes` | Ordered keys for search. The nine `Yes` rows above are exactly the current target list. Position lookup uses species and assembly labels actually present in the new hit CSV. |
| Synteny region lists, accession anchors and display thresholds | Defined in code as described in Sections 3 and 4. No synteny mode list, operon list, 70% coverage switch, or identity cutoff is read from metadata. |

## 6. Data-flow diagrams

### Overall flow

```mermaid
flowchart TD
    M["config/metadata.json"] --> D["download_genomes.py → download_genomes.sh"]
    M --> R["download_ref_proteins_data.sh"]
    D --> G["Genomic FASTA, GenBank, proteomes"]
    U["download_salp_proteins.py"] --> F["Reference FASTAs"]
    R --> F
    G --> H["find_homologs.py → reciprocal pipeline"]
    F --> H
    G --> S["genome_to_cds_context.py → synteny pipeline"]
    G --> P["extract_queries.py → gene-proximity pipeline"]
    G --> L["scripts/blastp standalone workflows"]
    F --> L
    H --> Y["Regulator summary"]
    S --> V["SVG and HTML"]
    P --> C["Gene-pair CSV"]
```

Text equivalent: genome and reference acquisition supply three independent main workflows plus the standalone scripts. The synteny figures and gene-pair tables do not consume the homolog summary. The reference acquisition shell also needs a legacy BLAST database for its two extracted records.

### Forward and reciprocal homologs

```mermaid
flowchart LR
    A["Reference FASTAs + Roseum proteome"] --> B["find_homologs.py → run_blastp.sh"]
    B --> C["*_S_roseum_homologs.txt"]
    C --> D["process_blastp_res.py"]
    D --> E["processed_blastp_results.csv"]
    E --> F["rec_blast.py → run_blastp.sh"]
    G["Reference proteome"] --> F
    F --> H["processed_reciprocal_blast_results.csv"]
    H --> I["filter_reciprocal_hits.py"]
    J["Reference GenBank or sequence"] --> I
    I --> K["reference_hits.csv"]
    K --> L["classify_reciprocal_hits.py"]
    E --> L
    L --> M["orthology_candidates.csv + developmental_regulators_summary.csv"]
```

Text equivalent: forward BLAST candidates are reduced to one representative HSP per subject. Each subject is searched against the reference proteome. The return-to-reference hit retains its rank among all reverse candidates and is joined with the forward rank.

### Genomic contexts and synteny

```mermaid
flowchart LR
    A["Target ID + genome FASTA + GenBank + proteome"] --> B["genome_to_cds_context.py"]
    B --> C["neighborhoods.faa"]
    B --> D["neighborhoods.json"]
    C --> E["all-vs-all_blast.sh"]
    E --> F["neighborhood_hits.tsv"]
    F --> G["tsv_processing.py"]
    G --> H["neighborhood_hits.csv"]
    H --> I["plot_build.py"]
    D --> I
    I --> J["SVG + HTML"]
```

Text equivalent: JSON carries genomic positions and FASTA carries protein sequences. The local all-vs-all comparison and its filtered table supply plot similarities. The plotter combines both inputs.

### BldC–SALP proximity

```mermaid
flowchart LR
    A["Roseum proteome + four metadata queries"] --> B["extract_queries.py"]
    B --> C["queries/*.faa"]
    C --> D["search.py → run_blastp.sh"]
    E["Nine metadata target proteomes"] --> D
    D --> F["bldc_salp_comparison_results.csv"]
    F --> G["results_processing.py"]
    H["Configured target GenBank files"] --> G
    G --> I["hit_positions.csv"]
    I --> J["find_pairs.py"]
    J --> K["gene_pairs.csv"]
```

Text equivalent: Roseum reference sequences identify target protein hits, each hit is mapped to all same-assembly GenBank CDSs, and family pairs are enumerated within that assembly and record.

### Independence of synteny modes

```mermaid
flowchart TD
    A["Common four-stage synteny scripts"] --> B["Default inputs"]
    A --> C["--bldc inputs"]
    A --> D["--bldc-seven inputs"]
    A --> E["--roseum-subroseum inputs"]
    B --> F["results/ → chromosome_synteny + plasmid_comparison"]
    C --> G["results/bldc/ → bldc_synteny"]
    D --> H["results/bldc_seven/ → bldc_seven_synteny"]
    E --> I["results/roseum_subroseum/ → roseum_subroseum_synteny"]
```

Text equivalent: each mode independently builds its data at its own paths using the same scripts. Default’s two figures share one input dataset. Seven-organism BldC derives some panel definitions from the ordinary BldC selection in memory and needs no ordinary BldC output files.

## 7. Data products and provenance

Status describes the observed saved artifact, separately from what current code would generate.

| Output file or directory | Produced by | Input files | Processing steps | Scientific meaning | Current status |
|---|---|---|---|---|---|
| `data/<genome>/` ZIP and nested NCBI package, plus configured flat files where present | NCBI Datasets and shell extraction for native layout | Versioned assembly accession | Obtain genome, annotations and proteins | Annotation release and sequence source | Configured files exist locally. The current downloader does not reconstruct the flat files; exact flat-file creation history is unknown. |
| `data/reference_proteins/*.faa` | Two download workflows and BLASTDB extraction | UniProt/NCBI references or legacy database | Download/validate or extract | Reference and query sequences | Present. The script that supplied a shared destination on the last write is unknown. |
| `data/blast_db/` | Shared runner, synteny shell, combined SALP shell and local legacy setup | Selected protein FASTAs | Build binary search indices | Search database, not direct scientific evidence | Local intermediate. Name and timestamps alone do not prove source identity. |
| `results/blastp_res/{AdpA,BldC,BldD,BldM,BldN,SsgB,WhiA,WhiB,WhiG,WhiI}_S_roseum_homologs.txt` | `find_homologs.py` / shared runner | Reference FASTAs and Roseum proteome | Forward search | Raw significant HSPs | Saved and schema-compatible. Exact historical invocation unknown. |
| `results/blastp_res/processed_blastp_results.csv` | `process_blastp_res.py` | Raw forward hits | Collect and rank | Ranked forward candidate accessions | Pre-Stage-1 artifact. Post-Stage-1 rank behavior tested synthetically. |
| `results/reciprocal_blast/processed_reciprocal_blast_results.csv` | `rec_blast.py` | Forward hits and proteomes | Reverse search | Raw reciprocal HSPs | Pre-Stage-1 snapshot. Current writer tested with mocked BLAST. |
| `results/reciprocal_blast/reference_hits.csv` | `filter_reciprocal_hits.py` | Raw reverse table, reference GenBank or FASTA/proteome | Rank and select designated reference hits | Return-to-reference evidence | Saved historical table. No post-fix regeneration recorded. |
| `results/reciprocal_blast/orthology_candidates.csv`, `results/developmental_regulators_summary.csv` | `classify_reciprocal_hits.py` | Forward ranks and reference-hit ranks | Join and flag RBH, then top three | Full and limited candidate summaries | Saved pre-fix results. Current classification need not match if duplicate HSPs or tied scores affect ranks. |
| `results/{neighborhoods.faa,neighborhoods.json,neighborhood_hits.tsv,neighborhood_hits.csv}` | First three default synteny stages | Eight selected neighborhoods | Extraction, export, all-vs-all and self-hit removal | Default neighborhood and similarity data | Saved, structurally consistent with the current default schema. Full current rerun not established. |
| `results/{chromosome_synteny,plasmid_comparison}.{svg,html}` | Default `plot_build.py` | Default neighborhood JSON/CSV | Normalized diagrams and similarities | Chromosome panel and chromosome/plasmid panel | Saved figures present. Exact render provenance unknown. |
| `results/bldc/`, `results/bldc_seven/` | Four synteny stages with respective flags | Selected BldC neighborhoods | Extraction, search, filtering, figures | Four-track and eight-track BldC comparisons | Saved JSON, FASTA, TSV, CSV and both figure formats. Current complete reruns not established. |
| `results/roseum_subroseum/` | Four synteny stages with paired flag | Configured Roseum and subroseum files | Two 21-CDS windows, BLASTP and plots | Local arrangement of BldC-like and SALP targets | Previously run end to end using local data. JSON has 42 CDSs; 41 proteins entered BLASTP because `CHC08_RS52085` lacks a protein ID. Both target pair hits and both figures are present. |
| `results/bldc_salp_comparison/queries/{BldC_chr,BldC_pl,SALP_chr,SALP_pl}.faa` | `extract_queries.py` | Configured Roseum proteome | Exact accession extraction | Four probe sequences | Present, query names match current metadata. No fresh extraction executed for this map. |
| `results/bldc_salp_comparison/{bldc_salp_comparison_results,hit_positions,gene_pairs}.csv` | Search, position and pairing scripts | Four queries, nine target proteomes and GenBank files | Hit discovery, position joins and separation | Broad proximity candidate inventory | **Historical.** Saved search lacks assembly provenance required by current code. Saved subroseum entries come from a different strain, and the historical code dropped the chromosome SALP query from pairing. Regeneration is still pending. |
| `results/developmental_regulators/{SsgA,SsgB,SsgC,SsgD,SsgE,SsgF,SsgG}_hits.tsv`, `SALP_comparison.tsv` in the same directory | `salp-find.sh`, `comp.py` | Seven Ssg references, combined proteomes | Search, target selection and bitscore/length | Comparisons to the plasmid SALP | Saved standalone outputs. No current rerun established. |
| `results/developmental_regulators/{BldD_hits,Salp_from_S_roseum_chr_hits,Salp_from_S_roseum_pl_hits}.tsv` | `BldD-find.sh`, `rev_salp-find.sh` | Reference FASTAs and legacy DBs | Directed searches | Additional cross-species similarity evidence | Saved standalone tables. DB versions used in original runs are unknown. |

### Two subroseum strains represented locally

The historical position and pair tables use chromosome `CP109068.1` with `WSA14147.1`, `WSA16700.1` and `WSA17830.1`. The local `GCA_041438065.1` genome FASTA labels that chromosome as NBC 01811. The saved pair distances of 2,730 and 6,059 intervening CDSs describe the historical source, not the configured CGMCC 4.2132 comparison. Current metadata points to `GCF_900188345.1` and the paired synteny matches `NZ_FZOD01000078.1`. The exact historical command line and database creation run are unknown.

| Verified region | BldC-like, 1-based inclusive | SALP, 1-based inclusive | Observed relationship |
|---|---|---|---|
| Roseum `NC_013596.1` | `WP_043658718.1` / `SROS_RS45410`, 9,934–10,149, reverse | `WP_012895742.1` / `SROS_RS45395`, 7,417–7,836, reverse | Two intervening CDSs, both reverse |
| Subroseum CGMCC 4.2132 `NZ_FZOD01000078.1` | `WP_245878899.1` / `CHC08_RS41825`, 19,854–20,096, forward | `WP_089212943.1` / `CHC08_RS41840`, 21,831–22,250, forward | Two intervening CDSs, both forward |

Saved paired-synteny HSPs report 62.857% identity over 70 alignment columns for BldC-like (`5.67e-26` in the Roseum-to-subroseum row), and 50.365% over 137 columns for SALP (`5.72e-42`). The hit table is separate from the historical broad proximity table.

## 8. Scientific methods and interpretation

| Method | Implemented behavior | Scientific interpretation | Limits |
|---|---|---|---|
| Protein similarity | BLASTP searches at `1e-5`; records identity, E-value, bit score, HSP length and whole-protein lengths. Shared runner reports query coverage per HSP. Standalone searches report subject-level query coverage. | A qualifying hit is a sequence-similarity candidate. Bit score and E-value characterize the alignment under the search conditions. | Search-space size affects E-values. Short or partial matches can qualify. No explicit identity or reciprocal requirement applies to raw searches. |
| Representative HSP and ranking | Main homolog pipeline keeps highest bit score per normalized subject, then lowest E-value. Exact ties retain input order; tied subjects are ordered by accession. | One candidate rank per distinct subject in the query group. | It discards other HSPs rather than merging their spans. Rank 1 can be assigned deterministically to a tied subject. |
| Reciprocal best hit | Candidate is forward rank 1 and its designated reference sequence ranks 1 in reverse BLAST. | Candidate orthology in the sampled reference and target proteomes. | Protein sequence accessions can represent multiple genomic loci. Duplications, missing models, incomplete coverage and score ties limit inference. No phylogeny, gene-tree reconciliation or functional test is implemented. |
| CDS neighborhood | Center on a labeled annotated CDS and take ten CDSs each way, wrapping a circular record and rejecting gaps or missing flanks. | A local set of annotated genes around a specified anchor. | Different annotation releases may change neighbor counts. The first matching accession can hide alternatives. Missing CDSs or record breaks can alter apparent organization. |
| Proximity | Join each qualifying hit to GenBank positions. Pair all cross-family candidates per organism, assembly and record. Calculate CDS count and nucleotide gap independently of strand, plus strand equality. | Direct observations about distance and orientation between annotated loci on one sequence. | No close-pair cutoff or circular origin correction. Negative values may reflect overlap under the implemented formula. Separate contigs leave linkage unresolved. |
| Synteny and ribbons | Center and orient on each anchor, color per reference-hit similarity, and draw qualifying pair ribbons only between neighboring plot tracks. | Visual comparison of local gene order, orientation and detected amino-acid similarity. | No global collinearity optimization or nucleotide alignment. Color and links do not establish orthology or horizontal transfer. Coverage is based on alignment columns. |
| Operon overlay | Bracket over `SROS_RS45360,SROS_RS53650,SROS_RS45370,SROS_RS45375,SROS_RS45380,SROS_RS46820,SROS_RS45390,SROS_RS45395,SROS_RS45400,SROS_RS45405,SROS_RS45410` in the default plasmid figure. | A fixed graphical annotation of a proposed group. | The repository does not calculate promoter evidence, cotranscription or experimental validation. The basis for the original proposed list is unknown. |
| Descriptive summaries | Counts of candidate hits, ranks, CDS distances, percent identity, coverage ratios and standalone bitscore per query residue. BLAST itself supplies E-values. | Descriptive comparison of the selected datasets. | No repository-level hypothesis test, uncertainty interval, multiple-test correction, enrichment analysis or species-wide frequency estimate. |

## 9. Implementation state and verification

### Stage 1 changes visible in current source

- `find_pairs.py` recognizes `SALP_chr` and explicitly rejects unfamiliar labels. It groups by assembly and record and carries both locus tags and CDS indices to the pair table.
- `search.py` builds databases under the temporary search directory from the configured proteomes and records the assembly. `results_processing.py` rejects missing or mismatched provenance, expands repeated accessions to all matching loci, and raises with a list of unmatched IDs before writing positions.
- `rec_blast.py` deduplicates candidate searches and replaces its result table after successful completion. Shared forward and reciprocal ranking deduplicates HSPs by subject, and classification uses the best retained reciprocal reference rank.
- These source changes did not rewrite saved output files or change the four synteny modes. Broad proximity and reciprocal analyses have no recorded post-fix end-to-end rerun. The earlier Stage 1 position check against local CGMCC 4.2132 annotation recovered the expected two-CDS pair without rerunning BLAST.

### Tests and coverage

The four test methods and their setup and nested helpers are enumerated in Section 3. All four passed during verification of this map. The test command is:

```bash
python -B -m unittest discover -s tests -v
```

These tests verify assembly labels and query grouping with synthetic annotations, search method arguments via a mock, ranking with fabricated alignments, and rerun behavior with a mocked subprocess. They do not download data or execute BLAST+. There are no automated end-to-end tests for acquisition, real forward/reverse BLAST, classification against real reference loci, any synteny mode, the standalone SALP/BldD runs, circular coordinate edge cases, fragmented windows or operon rendering. No record proves that a clean checkout can currently regenerate the complete saved output set.

### Reproducing the environment and comparing runs

The observed local interpreter was Python 3.14.10 with requests 2.34.2, Pandas 3.1.1, Biopython 1.88, Pydantic 2.14.4, pyGenomeViz 1.7.0 and Matplotlib 3.11.2. The local BLAST+ reports 2.16.0+. These are observed environment versions rather than pinned reproduction requirements or proof of historical tool versions. The current source uses modern Python type syntax and Pydantic’s v2 `model_copy()`. Matplotlib is imported directly, although the requirement list does not name it separately. The input packages and legacy databases, exact metadata paths, commands in Section 4, and capture of the actual software versions and file hashes are what a new researcher needs to compare a run to these artifacts. The exact sequences returned today by external reference endpoints and historical command lines cannot be established from the saved code.

For the standalone database-dependent steps, these are equivalent setup commands
using the current configured flat proteomes and the database prefixes expected by
the scripts. They are examples and were not executed for this map.

```bash
mkdir -p data/blast_db
makeblastdb -dbtype prot -parse_seqids \
  -in data/S_roseum/GCF_000024865.1_ASM2486v1_protein.faa \
  -out data/blast_db/S_roseum_proteins
makeblastdb -dbtype prot -parse_seqids \
  -in data/S_coelicolor/GCF_000203835.1_ASM20383v1_protein.faa \
  -out data/blast_db/S_coelicolor_proteins
```

## 10. Scope and inventory reconciliation

The first-party inventory contains **22 analysis and utility scripts** (15 Python and 7 Bash), plus **one Python test module**, for **23 inspected executable source files**. The function inventory contains **29 Python functions/methods** (21 production and eight in tests, including nested helpers) and **two Bash functions**. The inline Python used by the reference Bash manifest defines no functions. Top-level executable modules and scripts without functions are accounted for in Sections 1 and 4.

No first-party source file was unavailable. Installed third-party libraries, bytecode, binary database contents and SVG/HTML asset bodies were not reviewed as first-party code. Unknowns include original commands and exact input bytes behind some saved outputs, the historical creation of flat files and legacy BLAST databases, and the basis for the manual operon bracket. Current source behavior is reconstructable for the executable workflows. Live service responses and whether every workflow can be reproduced successfully today require external execution or data acquisition beyond this documentation task.

## 11. Plain-English overview

The project asks which developmental-regulator-like proteins occur in *Streptosporangium roseum*, where their genes are located, and whether their neighborhoods resemble those in related bacteria. It uses versioned bacterial assemblies, their genome/protein FASTA files and GenBank annotations, plus reference protein sequences mostly from *Streptomyces coelicolor*. Downloading provides inputs. Several analysis scripts also rely on flat files or prebuilt databases already present in the working copy.

One workflow searches the Roseum proteome with known regulators. It ranks distinct protein hits, searches each hit back against the reference proteome, and identifies cases where the original reference and Roseum candidate are both ranked first. The resulting CSVs are candidate lists. To distinguish chromosome from plasmid, the project uses specific target accessions and genomic annotations in separate analyses.

Another workflow cuts windows of 21 annotated CDSs around predefined anchors, exports their proteins and compares those proteins against one another. It plots gene arrows with the anchors oriented in the same direction. Ribbons show selected local protein similarities between adjacent tracks. Four independent modes use this process for SsgB/SALP, two BldC panels, and the Roseum–subroseum comparison. The first mode makes both chromosome and plasmid views from one dataset.

The broad proximity workflow starts from two Roseum BldC queries and two SALP queries. It searches nine proteomes, maps the reported proteins to every matching CDS in same-assembly GenBank files, and counts separation between BldC and SALP loci on the same record. Its saved historical subroseum results concern NBC 01811. The independently generated two-region plots concern CGMCC 4.2132 and have direct local support for two intervening CDSs in each sampled region. A researcher can inspect the saved figures and intermediate alignments now, while treating the old broad proximity and reciprocal summaries as historical until they are regenerated under the corrected code. Reproduction requires the correct assembly versions, matched annotation and protein files, reference FASTAs and required toolchain, followed by the command sequence for the chosen workflow.
