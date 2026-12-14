# NetIntegRank

Dysregulated subnetworks → integrated evidence ranking.

NetIntegRank is a modular Nextflow pipeline for identifying dysregulated subnetworks from a user-supplied gene-level score file and prioritising candidate targets by integrating network topology, structural druggability, and optional features.

This repository reflects the workflow developed during my PhD. The broader project data and related analyses can be found in the repository: `https://github.com/talgalper/PhD-MOC.git`.

---

**Current version: 2.0.** Rankings from 2.0 are not byte identical to rankings from the original version, 1.0 (March 2026), and 2.0 ships updated reference data. See [Version history](#version-history) at the end of this README for what changed.

---

## Overview

NetIntegRank currently runs three main stages:

1. **HHNet**
   - infers dysregulated clusters from a gene-level score file and a protein-protein interaction (PPI) network

2. **HHNet post-processing**
   - reconstructs cluster subnetworks
   - creates neighbour-enriched subnetworks
   - exports network artefacts
   - calculates node-level network metrics

3. **Ranking**
   - integrates network metrics with druggability scores
   - appends ML scores and citation counts
   - outputs ranked, incomplete, and filtered result tables

By default, **ML scores and citation counts are appended to the final outputs but are not used in the rank calculation**. Citation counts can be added to the ranking through `--ranking_features`, or `--subnet_ranking_features` in subnet mode (as `counts` or `counts_norm`); ML scores cannot, because they are joined after the ranking is calculated.

---

## Current execution model

The pipeline is currently configured primarily for **Conda-based execution**.

`nextflow.config` also contains `docker` and `apptainer` profiles, but this repository is most clearly set up and documented for `-profile conda`. Unless you have also configured suitable container images separately, Conda should be treated as the supported path. May add proper docker support at a later date.

Provided Conda environments:

- `envs/hhnet.yaml` — Python environment for HHNet
- `envs/r.yaml` — R environment for HHNet post-processing and ranking

---

## Requirements

### Core software

- **Java 17 or newer**
- **Nextflow** (version 2.0 of the pipeline is tested on Nextflow 26.10.5)
- **Conda / Miniconda**
- **nf-test** (for testing; version 2.0 of the pipeline is tested with nf-test 0.9.5)

### Platform

NetIntegRank is intended for POSIX-style environments such as:

- Linux
- macOS
- Windows via WSL

### Memory

HHNet builds `--cpus` hierarchies at once, and on the bundled STRING network each one can hold about 6.5 GB of memory until it finishes. Keep `--cpus` × 6.5 GB within the machine's RAM (see [`--cpus`](#general)).

---

## Installation

### 1) Clone the repository

```bash
git clone https://github.com/talgalper/netintegrank.git
cd netintegrank
````

### 2) Install Java 17+

Ensure a Java 17+ runtime is available:

```bash
java -version
```

If the reported version is older than 17, install a newer JDK before continuing.

### 3) Install Nextflow

A simple installation approach is:

```bash
curl -s https://get.nextflow.io | bash
mv nextflow /bin/
chmod +x /bin/nextflow
```

Make sure `/bin` is on your `PATH`, then verify:

```bash
nextflow -version
```

### 4) Install Miniconda

Install Miniconda (if you dont already have it) using the official installer for your platform, then initialise your shell:

```bash
conda init
```

Restart your shell and verify:

```bash
conda --version
```

> Recent Miniconda releases will not build any environment until Anaconda's Terms of Service for its default channels have been accepted: the first run stops with `CondaToSNonInteractiveError`, and the message gives the `conda tos accept` commands. Either accept them, or install [Miniforge](https://conda-forge.org/download/) instead of Miniconda; Miniforge uses only the conda-forge channel and has no such step. The pipeline's environments build with either.

### 5) Install nf-test

```bash
curl -fsSL https://get.nf-test.com | bash
mv nf-test /bin/
chmod +x /bin/nf-test
```

Verify installation:

```bash
nf-test version
```

### 6) Ensure scripts in `bin/` are executable

This repository relies on helper scripts in `bin/`. All three (`run_hhnet.sh`, `process_hhnet_results.R` and `run_ranking.R`) are called directly by name from the workflow, so missing executable permissions cause task failures.

A safe approach is to mark all scripts in `bin/` as executable:

```bash
find bin -type f \( -name "*.sh" -o -name "*.R" -o -name "*.py" \) -exec chmod +x {} +
```

At minimum, ensure:

```bash
chmod +x bin/run_hhnet.sh bin/process_hhnet_results.R bin/run_ranking.R
```

---

## Running the pipeline
> **Note -**
> If your run is interrupted, include `-resume` in the command and it will continue from the last cached save:
> `nextflow run main.nf -profile conda -resume \`
>   ...
>
> If it stopped during HHNet, the hierarchies HHNet had finished are kept in its run folder and only the rest are built (see [Caching](#caching)).

> If the run is repeatedly being stopped when trying to annotate IDs, try again later or restart the working environment. Sometimes it's just issues on the Ensembl server side.

> If a run stops because it would overwrite the results of an earlier run, it prints a command to run instead. See [Overwrite check](#overwrite-check).


### Example run (default params)

It is suggested to defaults (unless you are comfortable) which you can run easily by calling the default [parameter file](params/example_default.yaml) which you will need to update at the indicated fields. I would suggested making a copy of this file and changing the name to something more appropriate as well.

```bash
nextflow run main.nf -profile conda -params-file params/example_default.yaml
```

The params can be run in command line as well if you want to do your own scripting:
<details>
  <summary>show example commands</summary>

  ### Basic example

  ```bash
  nextflow run main.nf -profile conda \
    --outdir results \
    --scores path/to/scores.tsv
  ```

  This uses the bundled reference data. To use other reference files, add `--reference_dir` or any of `--ppi_network`, `--druggability`, `--ml_scores` and `--citations` (see [Required inputs](#required-inputs)).

  ### Example starter command

  A more explicit example (using DE scores) is:

  ```bash
  nextflow run main.nf -profile conda \
    --outdir results_example \
    --scores example/logFC_scores_abs.tsv \
    --hhnet_run_id example_run \
    --hhnet_num_permutations 100 \
    --hhnet_min_cluster_size 2 \
    --hhnet_n_clusters 0 \
    --ranking_network neighbours \
    --ranking_features "degree,betweenness,closeness,eigen_centrality,drug_score"
  ```
</details>

<br/>

Be sure to test the pipeline before your first run. Jump to the [testing section](#testing) below for more info.

---

## Required inputs

The only required input is:

* `--scores`

The reference data (PPI network, druggability scores, ML scores and citation counts) defaults to the files bundled in `assets/`, described under [Bundled reference data](#bundled-reference-data). To use other files:

* `--reference_dir`: a folder holding all four files under the bundled names (`STRING_physical_ENSG.csv`, `druggability_scores_annot.csv`, `ML_data.csv`, `PubTator3_counts.csv`)
* `--ppi_network`, `--druggability`, `--ml_scores`, `--citations`: one file each, used for that input in place of the file from `--reference_dir` or `assets/`

The reference files a run uses are printed when it starts.

Optional inputs include:

* `--gene_map`
* `--id_annot_cache`
* `--hhnet_run_id`
* `--hhnet_dir`

> To build newer versions of the reference data, see [Updating the reference data](#updating-the-reference-data).

---

## Bundled reference data

The files in `assets/` are the human reference datasets, and the pipeline uses them by default (see [Required inputs](#required-inputs)). Version 2.0 updated the PPI network, the druggability scores and the citation counts. The files that shipped with 1.0 (used in my PhD) are kept in `assets/legacy_data/` (see [Legacy data](#legacy-data)). To build newer versions, see [Updating the reference data](#updating-the-reference-data).

| File | Contents | Source |
|---|---|---|
| `STRING_physical_ENSG.csv`, `STRING_physical_geneSymbol.csv` | Physical protein-protein interactions with a combined score of at least 0.5: 231,955 interactions between 16,389 genes, as Ensembl gene IDs or as gene symbols | STRING v12.5 |
| `druggability_scores_annot.csv` | One structure-based druggability score per protein: 20,516 proteins, 19,433 gene names | AlphaFold DB v6 and SWISS-MODEL Repository structures, scored with fpocket and PocketMiner; gene names from Ensembl 116 |
| `PubTator3_counts.csv` | Number of PubMed articles that mention each gene: 24,507 genes | PubTator3; gene names from Ensembl 116 |
| `ML_data.csv` | Machine-learning target scores (`Prediction_Score_rf`) and the features behind them | Unchanged from 1.0 |

### STRING PPI network

<details>
<summary>How the network was built</summary>

* Built from STRING v12.5 `9606.protein.physical.links.full.v12.5.txt.gz` (physical interactions only), downloaded in November 2026 from https://string-db.org/cgi/download.
* Interactions with a `combined_score` of at least 500 are kept, and the score is stored divided by 1000 (0.5 to 0.999).
* Why 500 and not 400, STRING's "medium confidence": STRING 12.5 gives an interaction whose only evidence is a single experimental record (one study's entry in BioGRID or another interaction database) a combined score of 0.456 or 0.457. At a cut-off of 400, 164,458 of these single-study interactions passed, 38% of the network, and they turned the bait proteins of a few large affinity-purification studies into hubs with thousands of partners (TRIM67 had 4,787, linking it to 27% of the network's genes; 31 genes had 1,000 or more). Network centralities, and so the ranking, then favour those baits. At 500 no gene has 1,000 partners, and the largest hub is RPS27A, with 925.
* STRING protein IDs are mapped to Ensembl gene IDs through STRING's protein aliases (source `Ensembl_gene`) and to gene symbols through STRING's protein info file. STRING 12.5 reuses the 12.0 versions of both files.
* Each interaction is listed once.
* The gene-symbol file uses STRING's own gene names, which date from 2023 and differ from current names for some genes (for example `G6PC`, now `G6PC1`). The druggability and citation tables use Ensembl 116 names, so a renamed gene finds no match when the symbol file is the network. The Ensembl ID file avoids this, because the pipeline names its genes from Ensembl 116.

</details>

### Druggability scores

`druggability_scores_annot.csv` gives each human protein a structure-based druggability score, `drug_score`, between 0 and 1.

<details>
<summary>How the scores were built</summary>

* **Structures.** AlphaFold DB v6 models of the human reference proteome (UP000005640, https://alphafold.ebi.ac.uk), and for each protein the SWISS-MODEL Repository model (https://swissmodel.expasy.org/repository, models of release 2026-09.1) with a sequence identity of at least 60% and the best QMEANDisCo global score. AlphaFold DB provides proteins longer than 2,700 residues as overlapping fragments, and each fragment is scored on its own.
* **Filters.** Models shorter than 80 residues are not scored. Models are not filtered on their overall confidence: the confident-region rule below leaves out their poorly modelled parts instead, so a mostly disordered protein is still scored on its well-modelled regions.
* **Confident regions only.** Per-residue confidence (AlphaFold pLDDT, or the SWISS-MODEL QMEANDisCo local score multiplied by 100, so both are on a 0 to 100 scale) is used to ignore pockets in poorly modelled regions. A pocket or window counts only if its mean confidence is at least 70.
* **`FP_score`:** fpocket 4.2.3 (default settings) druggability of the best pocket whose lining residues pass the confidence rule.
* **`CP_score`:** PocketMiner cryptic-pocket score (Meller et al. 2023, *Nature Communications* 14:1177; code and model from the authors' repository, https://github.com/Mickdub/gvp, commit `187062d`). Each residue's prediction is averaged with the 10 residues on either side, and the highest average among windows that pass the confidence rule is kept.
* **`drug_score`** is the higher of the protein's best `FP_score` and best `CP_score` across its AlphaFold fragments and its SWISS-MODEL model.
* Proteins with no usable score have `drug_score` 0, so their genes are still ranked (928 proteins: 531 with no pocket or window in a confident region, 394 whose only structures are under 80 residues, and 3 that score 0).
* Gene names, descriptions and biotypes come from Ensembl 116, the release the pipeline names its genes with. There is one row per protein and gene name, and the pipeline keeps the highest `drug_score` per gene name.
* Proteins that Ensembl 116 does not link to a gene have no gene name, and their scores cannot reach the pipeline's genes. This includes a few well-known genes whose main UniProt protein Ensembl 116 does not record, for example POLR2A (P24928) and LIN52 (Q52LA3). Such genes have no `drug_score`, so the pipeline lists them in `final_ranked_incomplete.tsv` rather than ranking them.

</details>

<details>
<summary>Columns</summary>

| Column | Contents |
|---|---|
| `uniprot_id` | UniProt accession |
| `external_gene_name` | Ensembl 116 gene name; empty or `NA` where Ensembl has no match (such rows cannot join to the pipeline's genes) |
| `description`, `gene_biotype` | Ensembl 116 gene description and biotype |
| `FP_score` | Best fpocket druggability among confident pockets; 0 if none |
| `FP_source` | Structure that gave `FP_score`: `AF` (AlphaFold DB) or `SM` (SWISS-MODEL) |
| `FP_struct_score` | Overall confidence of that structure, 0 to 100 |
| `CP_score` | Best PocketMiner score among confident windows; 0 if none |
| `CP_source` | Structure that gave `CP_score`: `AF` or `SM` |
| `drug_score` | The higher of `FP_score` and `CP_score` |
| `drug_score_tool` | Tool that gave `drug_score`: `fpocket` or `PocketMiner` (fpocket on a tie); empty if no score |
| `drug_score_source` | Structure that gave `drug_score`: `AF` or `SM` (AlphaFold on a tie) |

</details>

### Citation counts

<details>
<summary>How the counts were built</summary>

* `counts` is the number of distinct PubMed articles in which PubTator3 found a mention of the gene. Every article counts, whatever its topic.
* Built from PubTator3's gene annotations (`gene2pubtator3.gz`, downloaded on 13 November 2026 from https://ftp.ncbi.nlm.nih.gov/pub/lu/PubTator3/). Mentions that PubTator links to more than one gene are left out.
* PubTator3 identifies genes by NCBI gene ID. These are named through Ensembl 116, so only human genes are kept, under the same gene names the pipeline uses. Where Ensembl links one NCBI gene to several genes (mostly near-identical paralogs), the gene that carries NCBI's own symbol is used.
* Columns: `symbol`, `counts`.

</details>

### ML scores

`ML_data.csv` is unchanged from 1.0. It was built in 2024 from the data available then (including STRING 12.0 network metrics) and has not been rebuilt for 2.0.

### Legacy data

`assets/legacy_data/` holds the reference files that 1.0 shipped with, so that 1.0 results can be reproduced. Pass one explicitly to use it, for example `--druggability assets/legacy_data/druggability_scores_annot2.0.csv`.

| File | Contents |
|---|---|
| `STRING_physical_ENSG_v12.0.csv`, `STRING_physical_geneSymbol_v12.0.csv` | STRING v12.0 physical network, combined score of at least 400 |
| `druggability_scores_annot2.0.csv` | The 1.0 druggability table, from AlphaFold DB v4 and 2024 SWISS-MODEL structures |
| `PubTator3_counts_2024-12.csv` | The 1.0 citation counts, from PubTator3 as downloaded in December 2024 |

---

## Updating the reference data

The bundled files are fixed at their release. To build newer versions, run `update_data.nf`, a separate workflow in the same repository. It downloads the current data, builds the tables with the same scripts and settings that built the bundled files, and writes them to a new folder. It never changes `assets/`.

```bash
# STRING and citation counts: minutes, on any machine
nextflow run update_data.nf -profile conda --datasets string,citations

# everything, druggability included: hours, on Linux (see below)
nextflow run update_data.nf -profile conda --datasets all --data_outdir reference_data/2027-03
```

Then point the pipeline at the new folder:

```bash
nextflow run main.nf -profile conda --scores my_scores.csv --reference_dir reference_data/2027-03
```

<details>
<summary>The output folder, datasets and options</summary>

The folder (by default `reference_data/<date>` in the folder you run from) holds:

* the four reference files under the names the pipeline reads. A file not rebuilt in the run is copied from `--reference_dir` (default `assets/`), or kept if the folder already has it from an earlier run, so the folder is always a complete set. `ML_data.csv` is always copied: it cannot be rebuilt.
* `provenance/`: a record per dataset (source addresses, versions, download dates, sizes, SHA-256 checksums, software versions and settings) and `MANIFEST.tsv`, which gives each file's checksum and where it came from.
* `build/`: the downloads and working files. They are reused when the run is repeated, so keep the folder if you may rebuild or rescore.

**Datasets** (`--datasets`, comma-separated, or `all`):

| Dataset | Builds | Needs |
|---|---|---|
| `string` | `STRING_physical_ENSG.csv`, `STRING_physical_geneSymbol.csv` | about 30 MB of downloads, a minute |
| `citations` | `PubTator3_counts.csv` | a 760 MB download, about 4 GB of memory, a few minutes, Ensembl 116 BioMart |
| `druggability` | `druggability_scores_annot.csv` | Linux, many CPUs (fpocket and PocketMiner take about 2 hours on 32 CPUs, 4 on 16), 11 GB of downloads, about 80 GB of free disk while it runs, Ensembl 116 BioMart |

The druggability rebuild checks the operating system, the free disk and the tools it needs before it starts, and stops with a message if one falls short. At the end it packs its large working files into compressed archives (`--pack_working_files false` keeps them unpacked), which leaves about 16 GB in `build/`, most of it the two download archives. The SWISS-MODEL archive is replaced with every SWISS-MODEL release and cannot be downloaded again later, so keep it if you may need to rebuild this version.

**Options:**

| Option | Default | Meaning |
|---|---|---|
| `--data_outdir` | `reference_data/<date>` | Folder for the new set |
| `--reference_dir` | `assets/` | Where the files that are not rebuilt are copied from |
| `--data_cpus` | all CPUs | CPUs for the druggability steps |
| `--string_version`, `--string_info_version` | `12.5`, `12.0` | STRING release of the links file, and of the protein info and aliases files (STRING 12.5 reuses the 12.0 files; for a release with its own, give the same version twice) |
| `--string_min_score` | `500` | Keep interactions with a `combined_score` of at least this, on STRING's 0-1000 scale (500 means 0.5; see [STRING PPI network](#string-ppi-network) for why it is not 400) |
| `--gene2pubtator3` | download | A kept copy of `gene2pubtator3.gz`, to rebuild an earlier citation table exactly (NCBI replaces the file with each PubTator3 release) |
| `--alphafold_version` | `latest` | AlphaFold DB version to download, or a number such as `6` |
| `--alphafold_structures`, `--swissmodel_structures` | download | Score a folder of your own structures instead of downloading that source (named `AF-<UniProt ID>-F<n>-model_v<n>.pdb` and `<UniProt ID>.pdb`; checked before scoring) |
| `--min_struct_conf_af`, `--min_struct_conf_sm` | `0`, `0` | Whole-model confidence filter (mean pLDDT 0-100, mean QMEANDisCo 0-1); 0 scores every structure |
| `--min_residues` | `80` | Structures shorter than this are not scored |
| `--min_conf` | `70` | Pockets and windows count only where their mean confidence is at least this |
| `--pocketminer_window`, `--pocketminer_threshold` | `10`, `0.7` | PocketMiner window (residues on either side) and hit threshold |
| `--pack_working_files` | `true` | Pack the druggability working files at the end |
| `--min_free_disk_gb` | `80` | Free disk the druggability rebuild needs before it starts (0 skips the check) |
| `--pocketminer_python` | conda environment | A Python with PocketMiner's packages, for runs without `-profile conda` |

The defaults are the settings that built the bundled files. Changing a scoring setting gives a table built by a different method; the setting is recorded in its provenance.

</details>

<details>
<summary>Stopping and resuming, Ensembl, environments</summary>

**Stopping and resuming.** Run the same command again with `-resume` and the same `--data_outdir`. Finished steps are skipped, and fpocket and PocketMiner carry on from the last structure they finished. To rescore with a different `--min_residues`, `--min_conf` or PocketMiner setting, rerun into the same folder with `-resume`: the structures and the per-structure fpocket and PocketMiner outputs are reused and only the tables are rebuilt. A different whole-model filter or a new data release changes the set of structures, so it goes into a new folder: the scoring steps refuse to reuse working files made from different structures.

**Ensembl.** The citation counts and the druggability gene names are looked up in the Ensembl 116 BioMart archive. When it is unreachable, these steps wait and try again (after 10, 20 and 40 minutes) before the run stops.

**Environments.** With `-profile conda`, `update_data.nf` uses `envs/data.yaml` (R, fpocket 4.2.3, aria2, zstd) and `envs/pocketminer.yaml` (Python 3.7 with TensorFlow 2.1.0 for PocketMiner). Building the PocketMiner environment compiles mdtraj, which needs a C compiler on the system (Linux: `build-essential`; macOS: the Xcode command line tools).

</details>

Each step can also be run by hand, without Nextflow: see [`data_scripts/`](data_scripts/README.md).

<details>
<summary>For maintainers: making a new set the bundled data</summary>

> **Maintainers:** to make a new set the bundled data, run `data_scripts/promote_data.sh <set folder> --label <dataset>=<version of the bundled file>` (for example `--label string=v12.5`). It checks the new files against the bundled ones, moves the bundled files to `assets/legacy_data/` under their version names, copies the new files in and lists what is left to do (README, test snapshot, version history). The provenance records stay in the set folder, outside git.

</details>

---

## Input formats

### 1) Gene-level score file (`--scores`)

Expected as a two-column table:

* **column 1:** `gene_id`
* **column 2:** `score`

Notes:

* `gene_id` must match the identifier namespace used in the PPI network
* a header row is allowed
* the second column must be numeric
* the pipeline does **not** convert signed values to absolute values internally
* users should provide scores in the exact form they want HHNet to use
* in the testing setup and in my PhD thesis, the supplied scores were typically **absolute differential expression logFC values**

---

### 2) PPI edge list (`--ppi_network`)

Expected format:

* **column 1:** gene/protein ID
* **column 2:** gene/protein ID

Optional:

* a header row. The first line is taken as a header when its first or second column has a usual column name (`protein1`, `gene2`, `node`, `source`, `target`, `from`, `to`, `a`, `b`, or a name that starts with `protein`, `gene` or `node`, then an optional `1` or `2`, then `_`, such as `protein1_ENSG` or `gene_a`), or when the file has a third column that holds a number on line 2 and text on line 1 (such as `combined_score`). Quotes and spaces around the names are ignored. Any other first line is read as an interaction, so remove a header with other names from a file of two columns. HHNet and the post-processing step use the same rule, and both say in the log when they skip a header.
* extra columns (these are ignored by the HHNet wrapper if only the first two columns are required)

The HHNet wrapper is expected to:

* remove self-loops
* collapse duplicated undirected edges
* generate internal indexed network files for HHNet

HHNet caches the work it does on a network so that later runs can reuse it; see [Caching](#caching).

---

### 3) Druggability (`--druggability`)

Required columns:

* `external_gene_name`
* `drug_score` (numeric, no missing values)

Scores are joined to genes by name, keeping the highest `drug_score` per gene name. Genes with no `drug_score` are not ranked; they are reported in `final_ranked_incomplete.tsv`. Other columns are ignored. The bundled table is described under [Druggability scores](#druggability-scores).

---

### 4) ML scores (`--ml_scores`)

Required columns:

* `Protein` (UniProt accession)
* `Prediction_Score_rf`

These scores are joined by UniProt accession after the ranking is calculated, so they are appended to the final output only and **cannot be used in `--ranking_features`**.

---

### 5) Citations (`--citations`)

Required columns:

* `symbol` (gene name)
* `counts`

Counts are summed per symbol and joined to genes by name. They are appended to the final output and are **not used for ranking unless included in `--ranking_features`** (as `counts`, or as `counts_norm`, which is log10 of the count). The bundled counts are described under [Citation counts](#citation-counts).

---

### 6) Optional gene mapping (`--gene_map`)

Optional TSV/CSV used to map Ensembl IDs to UniProt IDs and gene symbols, reducing or avoiding repeated annotation lookups (via Ensembl BioMart).

Recommended columns:

* `ensembl_gene_id`
* `uniprot_gn_id`

Useful additional column:

* `external_gene_name`

If `--gene_map` is not provided, the ranking stage attempts to reuse an annotation cache before falling back to online annotation lookup via Ensembl BioMart.

<details>
<summary>Note on the BioMart lookup (Ensembl 116)</summary>

**Note on the BioMart lookup.** Ensembl 116 (June 2026) is the last Ensembl release that includes BioMart, and it is served from the Ensembl archive site (`jun2026.archive.ensembl.org`). The pipeline queries that BioMart service directly over HTTPS rather than through the `biomaRt` R package, because the `biomaRt` versions available through conda can no longer connect to it. Gene names, descriptions, biotypes and UniProt IDs therefore reflect Ensembl 116. Both the HHNet post-processing stage and the ranking stage use this lookup, and it needs internet access unless every gene is already in the annotation cache (or, for the ranking stage, `--gene_map` is supplied).

</details>

---

## Key parameters

### General

* `--outdir`
  Output directory. A run stops if it already holds results from an earlier run (see [Overwrite check](#overwrite-check)).
  Default: `results`

* `--overwrite`
  Let a run replace the results of an earlier run, in `--outdir` and in its HHNet run folder, instead of stopping (see [Overwrite check](#overwrite-check)).
  Default: `false`

* `--reference_dir`
  Folder holding the four reference files under the bundled names. A per-file flag (`--ppi_network`, `--druggability`, `--ml_scores`, `--citations`) replaces that one file.
  Default: `assets/` in the pipeline folder

* `--cpus`
  CPUs for each of the three steps. HHNet builds this many hierarchies at once, and on the bundled STRING network (16,389 genes) each one can hold about 6.5 GB of memory until it finishes. Keep `--cpus` × 6.5 GB within the machine's RAM, with some to spare: on a 64 GB machine, at most 8. Smaller networks need less.
  Default: `4`

---

### HHNet

* `--hhnet_num_permutations`
  Default: `100`

* `--hhnet_network_name`
  Default: `STRING`

* `--hhnet_score_name`
  Default: `DE`

* `--hhnet_compile_fortran`
  Default: `auto`

* `--hhnet_run_id`
  Default: `null`

  Names HHNet's working folder, `bin/hierarchical-hotnet/runs/<hhnet_run_id>/`. Without a run ID, HHNet works in `bin/hierarchical-hotnet/` itself, which every run without one shares. Give each dataset its own run ID (see [Overwrite check](#overwrite-check)).

* `--hhnet_dir`
  Optional explicit path to an HHNet installation/directory

---

### HHNet post-processing

* `--hhnet_min_cluster_size`
  Default: `2`

* `--hhnet_n_clusters`
  Default: `0`
  Meaning: include all clusters meeting the minimum size threshold

* `--hhnet_seed`
  Default: `1234`

* `--hhnet_node_id_type`
  Default: `ensembl_gene_id`

* `--hhnet_plot_max_nodes`
  Default: `5000`

* `--hhnet_extra_colours`
  Default: `""`

  Optional comma-separated colours for clusters beyond the default palette.

---

### Ranking

* `--ranking_network` \
  Default: `neighbours`

  Options:

  * `neighbours` — use neighbour-enriched network metrics, ranked on `--ranking_features`
  * `subnet` — use cluster-only subnet metrics, ranked on `--subnet_ranking_features`

  Any other value stops the run at launch.

* `--ranking_features` \
  Default:
  `degree,betweenness,closeness,eigen_centrality,drug_score`

  Comma-separated numeric columns used in the averaged ranking in `neighbours` mode. `page_rank` is still in both metrics tables but not in either default list, because on an undirected network its order of genes closely follows `degree`; add it to the list to rank on it.

* `--subnet_ranking_features` \
  Default:
  `degree,betweenness,harmonic_centrality,eigen_centrality,drug_score`

  The same for `subnet` mode, with `harmonic_centrality` in place of `closeness`. The cluster-only subnet is usually in several pieces, because HHNet can put genes in one cluster that are linked only through genes outside it. Closeness averages only over the genes a gene can reach, so a gene with no link to another cluster gene has no closeness (`NA`) and would be set aside in `final_ranked_incomplete.tsv`, and a gene in a piece of two genes gets the highest possible closeness. Harmonic centrality counts a gene that cannot be reached as 0, so these genes get 0 or a low score and are still ranked. An empty list stops the run at launch in `subnet` mode.

  To rank `hhnet_subnet_metrics.tsv` by running `bin/run_ranking.R` directly, pass this list as its `--ranking_features`: the script's own default is the neighbours list.

* `--negative_features` 
  Optional - Comma-separated features that should be treated as negatively oriented during ranking.

* `--ranking_step` 
  Optional - Passed through to the ranking script when provided.

* `--gene_map` 
  Optional - Mapping table used instead of online lookup where possible.

* `--id_annot_cache` 
  Optional - Explicit cache path for Ensembl ↔ UniProt ↔ gene symbol annotation.

* `--write_rds`
  Optional - Controls whether RDS outputs are written. In practice, the ranking module currently behaves as though this is `true` unless explicitly disabled.

---

## Outputs

### 1) HHNet outputs

Published to:

```text
${outdir}/hhnet/
```

Main output:

```text
clusters_<network_name>_<score_name>.tsv
```

For example:

```text
results/hhnet/clusters_STRING_DE.tsv
```

---

### 2) HHNet post-processing outputs

Published directly under:

```text
${outdir}/hhnet_processing/
```

Key outputs include:

* `hhnet_subnet_metrics.tsv`
* `hhnet_neighbour_metrics.tsv`
* network artefacts generated by the post-processing script (images + graphml files)
* `id_annot_cache.tsv`

Both metrics tables have the same columns: `ensembl_gene_id`, `external_gene_name`, `description` and `gene_biotype`; the network metrics `degree`, `betweenness`, `closeness`, `harmonic_centrality`, `eigen_centrality` and `page_rank`, each computed within that table's graph; then `cluster` and `source`. `harmonic_centrality` is the mean of 1/distance to every other gene in the graph, where a gene that cannot be reached adds 0. The neighbour-enriched graph is usually one connected piece, but the cluster-only subnet is usually in several, so in `hhnet_subnet_metrics.tsv` `closeness` is `NA` for a gene with no link to another cluster gene and 1 for a gene in a piece of two. Subnet mode therefore ranks on `harmonic_centrality` instead (see [`--subnet_ranking_features`](#ranking)).

In both metrics tables, `betweenness`, `closeness`, `harmonic_centrality`, `eigen_centrality` and `page_rank` are rounded to 10 decimal places. Digits beyond that are floating-point noise that varies with the version of the numerical libraries Conda installs. Rounding removes it, so the tables and the ranking built on them are not affected (checked across OpenBLAS 0.3.30 and 0.3.34).

---

### 3) Ranking outputs

Published to:

```text
${outdir}/ranking/
```

Main outputs:

* `final_ranked.tsv`
* `final_ranked.rds` *(optional: can disable rds writing)*
* `final_ranked_incomplete.tsv`
* `final_ranked_incomplete.rds` *(optional: can disable rds writing)*
* `final_ranked_missing_external_gene_name.csv`
* `final_ranked_missing_annotations.tsv`
* `id_annot_cache.tsv` *(optional; copied out if a cache file was written/reused)*

### Output interpretation

* `final_ranked.tsv`
  Final ranked table for complete cases included in ranking. Genes are ranked once for every combination of feature weights (rank 1 is best); `avg_rank` is a gene's mean rank across those combinations and `rank_variance` is the variance of its ranks. Under any one combination, genes with equal scores share the average of the ranks they span, so genes with identical ranking features receive the same `avg_rank`. Rows are sorted by `avg_rank`, then by gene name.

* `final_ranked_incomplete.tsv`
  Rows retained for reporting but excluded from complete ranking because one or more required ranking fields were missing (e.g. `drug_score`).

* `final_ranked_missing_external_gene_name.csv`
  Rows removed because `external_gene_name` could not be resolved.

* `final_ranked_missing_annotations.tsv`
  Ranked genes that could not be matched to one or more annotation sources (ML scores and/or citation counts). These genes are still present in `final_ranked.tsv` with `NA` in the unmatched columns. The `missing_annotation_fields` column lists which source(s) were absent (e.g. `counts`, `Prediction_Score_rf`, or `counts;Prediction_Score_rf`).

---

## Testing

This repository uses **nf-test**.

### Full pipeline smoke test

If your repository includes `tests/main.nf.test`, run:
> Use this for a quick check before committing: it runs a stub smoke test and one real end-to-end run, and compares the outputs against the stored snapshot. Two more stub tests check that a wrong `--ranking_network` or an empty `--subnet_ranking_features` stops the run at launch.

```bash
nf-test test tests/main.nf.test --profile conda --verbose
```

This is useful for checking that the main workflow can execute end-to-end in the expected testing configuration.

<details>
<summary>Module tests, running every test, and notes</summary>

### Module-level tests

You can also run individual module tests, for example:
> Don't worry about these tests unless your only using one component of the pipeline.

```bash
nf-test test tests/modules/local/hhnet.nf.test --profile conda --verbose
nf-test test tests/modules/local/hhnet_post.nf.test --profile conda --verbose
nf-test test tests/modules/local/ranking.nf.test --profile conda --verbose
```

Run them in this order: each reads what the one before it wrote to `tests/results/`. The HHNet test also checks that the header row of the test network is not read as an interaction, and runs a copy of the network without its header, which must give the same network and the same clusters (in HHNet run folder `test_noheader`).

### Running all tests

If your repository is organised with the standard `tests/` layout, you can run all tests with:
> Use this after changing a single stage: it runs the full pipeline test above plus the three module tests, so it takes noticeably longer. It also runs two sets of quick stub tests: `tests/overwrite_check.nf.test` (the [overwrite check](#overwrite-check)) and `tests/update_data.nf.test`.

```bash
nf-test test tests --profile conda --verbose
```

### Notes on testing

* the tests assume the Conda profile is available
* the tests may rely on files under `tests/fixtures/`, `tests/results/`, and `assets/`
* failures involving `command not found` or `permission denied` often indicate that scripts in `bin/` are not executable

</details>

---

## Practical notes

### Annotation cache behaviour

Two different stages may write annotation cache files:

1. **HHNet post-processing** writes:

   * `hhnet_processing/id_annot_cache.tsv`

2. **Ranking** writes or reuses:

   * `${outdir}/ranking/id_annot_cache.tsv` by default
   * or a user-specified path via `--id_annot_cache`

This is expected and can be useful when re-running the pipeline. You may experience issues connecting to the Ensembl servers here in which case retry or try again later.

### Internet access

Two stages look up gene annotation online (see the note under "Optional gene mapping"):

* **HHNet post-processing** queries Ensembl BioMart on every run that is not resumed from Nextflow's cache, so it needs internet access.
* **Ranking** needs internet access unless `--gene_map` is provided or its annotation cache already covers every gene.

### Overwrite check

Before anything runs, the pipeline checks whether the run would overwrite the results of an earlier run. If it would, it stops and prints a command to run instead. Two places are checked:

* **The output folder (`--outdir`).** The run stops if the folder already holds `hhnet/`, `hhnet_processing/` or `ranking/`. The one exception is a `-resume` of the run that wrote them, from the same score and PPI files.
* **HHNet's run folder.** HHNet does its work in `bin/hierarchical-hotnet/runs/<hhnet_run_id>/`, or in `bin/hierarchical-hotnet/` itself when no run ID is set; the folder is printed when a run starts. The run stops if the folder holds a run made from a different score file or PPI network, or a run made by an earlier version, which did not record its input data. Rerunning the same data in the same folder is safe and does not stop.

The message says what would be overwritten and gives your command back twice, ready to copy:

* with a new `--hhnet_run_id` and/or `--outdir`, named after the score file and checked to be free (`B.csv` gives run ID `B` and output folder `results_B`; `B_2`, `results_B_2` and so on if those are taken);
* with `--overwrite true`, which runs anyway. Files with the same names are replaced; files the new run does not make, such as network plots that are skipped for large networks, are left where they are.

<details>
<summary>Example message</summary>

```text
This run would overwrite the results of an earlier run, so it stopped before running anything.

  * --outdir results already holds results: hhnet/, hhnet_processing/, ranking/ (run tiny_euler, started 2026-11-23 17:08:29, from scores /home/me/data/A.csv).
  * HHNet run folder /home/me/NetIntegRank/bin/hierarchical-hotnet/runs/A holds an HHNet run made from other input data (scores /home/me/data/A.csv).

To keep the earlier results, give this run its own run ID and output folder:

    nextflow run main.nf -profile conda --scores data/B.csv --hhnet_run_id B --outdir results_B

To replace them, add --overwrite true. Files with the same names are replaced; files this run
does not make are left where they are:

    nextflow run main.nf -profile conda --scores data/B.csv --hhnet_run_id A --overwrite true
```

</details>

To run several datasets, give each its own run ID and output folder. `--scores` takes one file; a pattern that matches several files stops with an error.

```bash
for f in data/*.csv; do
  name=$(basename "$f" .csv)
  nextflow run main.nf -profile conda --scores "$f" --hhnet_run_id "$name" --outdir "results_$name"
done
```

Each HHNet run folder records the files it was made from, with their SHA-256, in `data/run_inputs.tsv`. Each output folder records the run that wrote it in `pipeline_info/run_record.tsv`: Nextflow session and run name, start time, the score and PPI files with their SHA-256, and the command.

### Caching

HHNet keeps work that later runs can reuse: the similarity matrix of each PPI network, and the permutations and hierarchies of each combination of network, scores and number of permutations. A run that stops part-way keeps the hierarchies it finished, so running it again builds only the rest.

<details>
<summary>How the caches work</summary>

**Similarity matrix**

Similarity matrices generated by HHNet are cached under `<hhnet_dir>/cache/similarity_matrices/` keyed by a hash of the indexed PPI edge list. Reusing the same processed PPI network skips the eigendecomposition step on future runs, provided the cache location is writable.

**Intermediate files**

The permutation bins, permuted scores, and hierarchy files are cached under `--hhnet_intermediate_cache_dir` (default `bin/hierarchical-hotnet/cache/hhnet_intermediates/`), keyed by a combined SHA-256 hash of the indexed PPI and score file and by the number of permutations, so a run with a different `--hhnet_num_permutations` computes its own. On a cache hit the three most expensive parallel steps are skipped entirely and their outputs are linked into the current run directory before `process_hierarchies` executes as normal. A run that has to compute its intermediates first removes any links an earlier run left in its folder, so it never writes into another run's cache entry.

A stable path outside the Nextflow work directory is recommended so the cache persists across `-resume` runs and `nextflow clean`:

```groovy
// nextflow.config
params.hhnet_intermediate_cache_dir = "${projectDir}/cache/hhnet_intermediates"
```

Add `cache/` to `.gitignore` to keep it out of version control.

**Restarting a run**

Building the hierarchies, one from the scores and one for each permutation, is the slowest step of a run. Each one is written to the HHNet run folder (`intermediate/<network_name>_<score_name>/`) under a temporary `.part` name and renamed only when it is complete. A run that computes its intermediates (no cache hit) keeps the hierarchies its folder already holds from the same indexed network and scores, recorded in `hierarchy_inputs.tsv` in that folder, and builds only the missing ones; the log says `Hierarchies: <k> of <n> already built; building <n - k>`. Hierarchies from another network or score file, or from earlier versions (which did not record their inputs), are removed first. A run that is stopped, by `Ctrl+C` or by losing the machine, therefore loses only the hierarchies it was building at the time. The run folder is outside Nextflow's work directory, so this works for a `-resume` and for any run of the same data with the same `--hhnet_run_id`.

</details>

---

## Version history

Key changes between versions, newest first.

### 2.0 (November 2026)

The first update to the original version. **Rankings from 2.0 are not byte identical to rankings from 1.0.**

<details>
<summary>What changed in 2.0</summary>

* **Gene annotation queries Ensembl BioMart directly.**
  Ensembl 116 (June 2026) is the last Ensembl release that includes BioMart, and the `biomaRt` R package versions available through Conda can no longer connect to it. Both R stages now send their queries straight to the Ensembl 116 archive over HTTPS, and the R environment installs `httr` instead of `biomaRt`. Gene names, descriptions, biotypes and UniProt IDs are therefore fixed at Ensembl 116. See the note under "Optional gene mapping" above.

* **Network metrics are rounded to 10 decimal places.**
  In 1.0, `betweenness`, `closeness`, `eigen_centrality` and `page_rank` were written at full floating-point precision. Their last digits changed with the version of the linear algebra library (OpenBLAS) that Conda happened to install, and that was enough to change the ranking from one installation to the next. With rounding, the OpenBLAS versions installed in March and in November 2026 (0.3.30 and 0.3.34) give identical metrics tables and an identical ranking from the same inputs.

* **Tied genes share a rank.**
  Under each combination of feature weights, genes with equal scores now receive the average of the ranks they span. In 1.0 they were ranked in the order they appeared in the metrics table, which follows the row order of the PPI file. `final_ranked.tsv` is now sorted by `avg_rank`, then by gene name.

* **Subnet mode ranks on harmonic centrality instead of closeness.**
  Both metrics tables have a new `harmonic_centrality` column, and `--ranking_network subnet` now ranks on the new `--subnet_ranking_features` (default `degree,betweenness,harmonic_centrality,eigen_centrality,drug_score`). The cluster-only subnet is usually in several pieces, and closeness counts only the genes a gene can reach, so cluster genes with no link to another cluster gene had no closeness and were left out of the ranking, and the genes of a two-gene piece scored as high as possible. Harmonic centrality counts unreachable genes as 0, so every cluster gene with a gene name and a druggability score is now ranked (see [`--subnet_ranking_features`](#ranking)). `--ranking_features` applies to neighbours mode, which is unchanged. `--ranking_network` must be `neighbours` or `subnet`: other values used to run subnet mode, and now stop the run at launch.

* **PageRank is no longer a default ranking feature.**
  The defaults are now `degree,betweenness,closeness,eigen_centrality,drug_score` for `--ranking_features` and `degree,betweenness,harmonic_centrality,eigen_centrality,drug_score` for `--subnet_ranking_features`. On an undirected network PageRank orders genes much as degree does, so it added a second copy of degree to the ranking rather than new information. With five features instead of six, the ranking averages over 1,001 combinations of feature weights instead of 3,003 (at the default `--ranking_step` of 0.1), so it does about a third of the work. Both metrics tables still have the `page_rank` column, and adding `page_rank` to either list ranks on it as before.

* **Updated for Nextflow 26.10.**
  The workflow now uses the current `channel.fromPath` spelling in place of the deprecated `Channel.fromPath`, and the two R scripts are called by name from `bin/` in the same way as `run_hhnet.sh`, so they must be executable (see Installation, step 6). `nextflow lint` reports no errors or warnings. The full test suite passes on Nextflow 26.10.5 with nf-test 0.9.5, with outputs identical to those from Nextflow 26.04.6.

* **HHNet environment pinned for macOS.**
  From 13 November 2026, the conda-forge builds of `libcxx` (the C++ standard library Conda installs on macOS) no longer contain a function that matplotlib 2.1 needs, so on macOS HHNet failed when it drew its cluster-size plot. `envs/hhnet.yaml` now requires `libcxx<23`. Linux does not use `libcxx`, so results there are unaffected. It also requires `zlib=1.2.13`: without it, Conda on macOS chose between two sets of compression and image libraries from one run to the next, and the pin keeps the set the tests were run with (Linux already gets that set). The test suite gives identical outputs on macOS and Linux.

* **HHNet's intermediate cache is keyed on the number of permutations as well.**
  The cached permutation bins, permuted scores and hierarchies were looked up by the PPI network and the scores only, so a run with more permutations than a cached entry reused that entry: HHNet then stopped with a missing-file error or, when files from an earlier run under the same `--hhnet_run_id` were still in its folder, used those without a warning. The key now includes `--hhnet_num_permutations`. Results are unchanged for runs that did not change the permutation count; cache entries made by earlier versions are not reused, so they are recomputed once.

* **HHNet no longer writes into another run's cache entry.**
  When HHNet reuses cached intermediate files, it links them into its run folder. If the next run in that folder had a different score file or PPI network, HHNet wrote its new files through those links and replaced the earlier data's cached files, so a later run of the earlier data reused the wrong files without a warning. A run that computes its intermediates now removes those links first. Runs that kept each dataset in its own run folder were not affected. If runs with different data shared a run folder before this change, delete `bin/hierarchical-hotnet/cache/hhnet_intermediates/` so the cache is rebuilt.

* **The header row of a PPI file is no longer read as an interaction.**
  HHNet and the post-processing step each decided whether the first line of the PPI file was a header from a list of column names that did not include the pipeline's own (`protein1_ENSG`, `protein1_symbol`), so the header of the bundled networks was read as an interaction between two genes named after the columns. The pair had no score and no link to any other gene, so it never reached a cluster or a metrics table, but it was part of the network HHNet builds its similarity matrix from. Both now recognise the header by the same rule, which also covers quoted names and a score column (see [Input formats](#input-formats)), and both say in the log when they skip one. The similarity matrix of a network with a header row is rebuilt once, under a new cache key.

* **Tab-separated PPI files with quoted names work in the post-processing step.**
  HHNet removed the quotation marks around gene names in a tab-separated PPI file, but the post-processing step kept them, so no cluster gene matched the network and the step stopped with an error (or wrote metrics tables with no rows). It now removes them too, as it already did for comma-separated files.

* **HHNet keeps finished hierarchies when a run is restarted.**
  A run builds one hierarchy from the scores and one per permutation, which on a full network takes days. A rerun after a stop built them all again. Each hierarchy is now written under a temporary name and renamed when it is complete, and a rerun into the same HHNet run folder, such as a `-resume`, keeps the hierarchies already built from the same network and scores and builds only the missing ones. Hierarchies from other inputs are removed first (see [Caching](#caching)). Results are unchanged.

* **HHNet's hierarchy jobs no longer crawl on large Linux machines.**
  At every step of building a hierarchy, HHNet makes a new full-size copy of part of the similarity matrix. On Linux the memory allocator returned each copy to the system as soon as it was freed and had to fetch fresh memory for the next one, and with many jobs at once the system spent nearly all its time doing that: on a 128-core machine each hierarchy took about 100 minutes. `run_hhnet.sh` now sets two allocator settings for the hierarchy jobs, `MALLOC_MMAP_MAX_=0` and `MALLOC_TRIM_THRESHOLD_=68719476736`, so that freed memory is kept and reused: on the same machine a hierarchy took 5 to 7 minutes with 64 jobs at once. Values already set in your environment are kept, and macOS ignores the settings. Results are unchanged. Each job now holds its peak memory, about 6.5 GB on the bundled network, until it finishes, so keep `--cpus` × 6.5 GB within the machine's RAM (see [`--cpus`](#general)).

* **Runs stop instead of overwriting earlier results.**
  Before anything runs, the pipeline checks for an output folder that already holds results (unless the run resumes the run that wrote them, from the same input data) and for an HHNet run folder holding a run made from other data. If it finds either, it stops, says what would be overwritten, and prints the command twice: with a new `--hhnet_run_id` and/or `--outdir`, and with the new `--overwrite true`, which runs anyway (see [Overwrite check](#overwrite-check)). HHNet run folders record their input data in `data/run_inputs.tsv` and output folders record the run that wrote them in `pipeline_info/run_record.tsv`; folders made by earlier versions have no record, so a run into one stops until it gets a new name or `--overwrite true`. `--scores` must name a single file: a pattern matching several files used to run only one of them, and now stops with an error. Each run prints the HHNet run folder it uses.

* **Updated reference data.** The new files are described under [Bundled reference data](#bundled-reference-data); the files that shipped with 1.0 are kept in `assets/legacy_data/` (see [Legacy data](#legacy-data)).
  * *PPI network:* STRING 12.0 to 12.5, with the cut-off raised from a combined score of 400 to 500, because at 400 STRING 12.5's single-study interactions make the baits of a few large studies into hubs with thousands of partners (see [STRING PPI network](#string-ppi-network)). 231,955 interactions between 16,389 genes. Each interaction is now listed once.
  * *Druggability:* rebuilt from new structures (AlphaFold DB v4 to v6, SWISS-MODEL Repository 2024 to 2026), with fpocket and PocketMiner run again on every structure. Pockets and windows now count only in confidently modelled regions, which replaces the filter on whole-model confidence, and the 80-residue minimum applies to both tools. Gene names come from Ensembl 116, the release the pipeline names its genes with. The file is renamed `druggability_scores_annot.csv` (was `druggability_scores_annot2.0.csv`) and columns are renamed: `uniprot_gn_id` to `uniprot_id`, `Fpocket_method` to `FP_source`, `struct_score` to `FP_struct_score`, `PocketMiner_method` to `CP_source` and `source` to `drug_score_source`; `drug_score_tool` is new. The pipeline reads only `external_gene_name` and `drug_score`.
  * *Citation counts:* regenerated from PubTator3 as downloaded on 13 November 2026. Every article is counted, for human genes only, named from Ensembl 116.
  * *ML scores:* unchanged.

* **Bundled reference data used by default.** `--ppi_network`, `--druggability`, `--ml_scores` and `--citations` default to the files in `assets/`, so `--scores` is the only required input. `--reference_dir` points a run at another folder of reference files, and each run prints the reference files it uses.

* **Updating the reference data.** `update_data.nf` builds new versions of the PPI network, druggability and citation files into a new folder, used with `--reference_dir` (see [Updating the reference data](#updating-the-reference-data)). `--string_min_score` sets the STRING cut-off (default 500). The scripts it runs are in `data_scripts/`, with instructions for running them by hand in its README.

* **Input formats corrected.** The input-format section now lists the columns the pipeline actually requires, and says that ML scores cannot be used as a ranking feature.

* **The test snapshot was re-recorded** to match the new outputs.

</details>

### 1.0 (March 2026)

The original version: HHNet clustering, post-processing into network metrics, and integrated evidence ranking, run through Nextflow with Conda. Gene annotation used the `biomaRt` R package against the live Ensembl BioMart service.

---

## Acknowledgement

NetIntegRank is based on work developed during my PhD, with a focus on dysregulated subnetwork discovery and integrated evidence ranking for small molecule target prioritisation in cancer. 

This pipeline calls on several tools designed by other talented groups so be sure to check out their projects as well:
- Hierarchical HotNet: https://github.com/raphael-group/hierarchical-hotnet.git
- Fpocket: https://github.com/Discngine/fpocket.git
- PocketMiner: https://github.com/Mickdub/gvp.git
