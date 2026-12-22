# Stingless Bee Gut Microbiome - Group size

**16S amplicon analysis and qPCR-based absolute abundance estimation for stingless bee (*Meliponini*) gut microbiomes**

Code repository for:

> **Gain and loss of gut symbionts during stingless bee diversification is linked to host group size**  
> Villabona et al. — *Proceedings of the Royal Society B* (accepted)

The version of this code used for the paper (v1.0.0) is archived at Zenodo:
[10.5281/zenodo.25510426](https://doi.org/10.5281/zenodo.25510426).

---

## Overview

This pipeline processes 16S V4 amplicon data from stingless bee gut samples to characterize symbiont community composition, estimate absolute abundances using qPCR, and test associations with host colony size using phylogenetic comparative methods.

The paper analyses **two independent datasets**, and this repository is organised
around that split:

- **Global dataset** (`M001`–`M187`) — 50 species from 15 countries, carrying the
  colony-size traits, the qPCR data and the phylogeny. Handled by scripts 01–03 below.
- **Costa Rica dataset** (`J01`–`J190`) — 5 species across 9 colonies, densely sampled
  within species and colonies. Handled by its own standalone script; see
  [Costa Rica dataset](#costa-rica-dataset).

The two were sequenced and processed separately and their ASV identifiers are **not
comparable**, so they are never pooled.

### Global dataset

The global-dataset pipeline consists of three sequential R Markdown scripts:

```
01_Decontam_and_Filtering.Rmd   →   02_Microbiome_Analysis.Rmd   →   03_qPCR_and_AbsAbundance.Rmd
```

Each script reads inputs from `data/` and writes processed outputs to `data/processed/` and figures to `figures/raw/`. **Scripts must be run in order.**

---

## Pipeline Workflow

### 01 — Decontam and Filtering
- Merges sequencing metadata with collection metadata (Claus et al.)
- Detects and removes contaminants using the prevalence method ([`decontam`](https://github.com/benjjneb/decontam), threshold = 0.5)
- Filters samples with >25% contaminant read load
- **Outputs:** `phyloseqOBJ.rds`, `muestras_a_eliminar.rds`, `contamdf.prev05.rds`, `metadata_2025.txt`

### 02 — Microbiome Analysis
- Alpha diversity (Shannon index, Richness) with PGLS against colony size
- Beta diversity: CLR-PCA ([microViz](https://david-barnett.github.io/microViz/)) and Bray-Curtis PCoA with PERMANOVA ([vegan](https://vegandevs.github.io/vegan/))
- Composition barplot annotated by biogeographic region
- Symbiont relative abundance by bee genus (boxplots)
- Pagel's lambda test and ancestral state reconstruction for symbiont presence/absence ([corHMM](https://github.com/thej022214/corHMM), [phytools](https://github.com/liamrevell/phytools))
- Phylogenetic logistic regression of symbiont presence/absence on log colony size ([phylolm](https://cran.r-project.org/package=phylolm) `phyloglm`, `logistic_MPLE`)
- **Outputs:** `alpha_table.rds`, `pruned_tree.rds`, `metadata_symbionts.rds`, `discrete_*.rds`, figures

### 03 — qPCR and Absolute Abundance
- Processes qPCR triplicates: outlier filtering and efficiency correction
- Estimates total 16S gene copies per sample
- Calculates absolute symbiont abundance = relative abundance × total 16S copies per µL
- Boxplots of absolute abundance by bee genus
- PGLS of absolute abundance against colony size
- **Outputs:** `qpcr_filtered.rds`, `unique_all_avg.rds`, `estimated_abs_abundance_*.tsv`, `OTUs_AbsAbun.tsv`, figures

### Costa Rica dataset

`CostaRica_Microbiome_Analysis.Rmd` is **standalone** — it does not depend on scripts 01–03
and can be knitted on its own. It analyses the Costa Rica collection (5 species,
9 colonies, 1,928 ASVs across 191 samples), which was processed through QIIME 2 rather than
the DADA2-in-R route used for the global dataset.

- Taxonomy cleaning, including manual LCA corrections and a fix for the SILVA
  "Giliamella" misspelling
- Rarefaction curves; rarefies to 2,500 reads per sample
- Composition: iris plot (CLR-PCA) and barplots by species and family
- Beta diversity: Bray-Curtis PCoA and CLR-PCA, overall and per species by colony
- PERMANOVA overall and per species, with `betadisper` checks for dispersion homogeneity
- *T. angustula* PCoA coloured by *Gilliamella* presence/absence (1% per-individual cutoff)
- Symbiont relative abundance and mirror histograms
- Sampling map of Costa Rica with elevation
- **Inputs:** `CostaRica_ASV_table.tsv`, `CostaRica_taxonomy.tsv`, `CostaRica_metadata.tsv`
- **Outputs:** `figures/raw/FigS2_ordination.pdf`, `figures/raw/FigS3_shannon_diversity.pdf`, `figures/raw/FigS4_symbiont_mirror_log.pdf`

This script reconstructs its `phyloseq` object directly from the three deposited tables, so
it runs against the archived data without any intermediate object.

---

## Computing Environment

All analyses were performed locally on macOS using **R ≥ 4.2** and **RStudio**. No HPC cluster is required.

---

## Requirements

### R packages

**Amplicon analysis:**
- [phyloseq](https://joey711.github.io/phyloseq/) — OTU/ASV data management
- [microViz](https://david-barnett.github.io/microViz/) — ordination and visualization
- [vegan](https://vegandevs.github.io/vegan/) — PERMANOVA and diversity metrics
- [decontam](https://github.com/benjjneb/decontam) — contaminant detection

**Phylogenetic comparative methods:**
- [ape](https://cran.r-project.org/package=ape) — phylogenetic trees and Brownian motion models
- [nlme](https://cran.r-project.org/package=nlme) — PGLS with `corBrownian`
- [phytools](https://github.com/liamrevell/phytools) — ancestral state reconstruction
- [corHMM](https://github.com/thej022214/corHMM) — hidden Markov models for discrete traits
- [phylolm](https://cran.r-project.org/package=phylolm) — phylogenetic logistic regression (`phyloglm`)

**Visualization:**
- [ggplot2](https://ggplot2.tidyverse.org/) (via tidyverse) — plotting
- [cowplot](https://wilkelab.org/cowplot/) — multi-panel figure assembly
- [RColorBrewer](https://cran.r-project.org/package=RColorBrewer) — color palettes
- [ggpubr](https://cran.r-project.org/package=ggpubr), [gridExtra](https://cran.r-project.org/package=gridExtra), [smplot2](https://github.com/smin95/smplot2) — additional plot utilities

**Data handling:**
- [tidyverse](https://www.tidyverse.org/) — data wrangling
- [vroom](https://vroom.r-lib.org/), [reshape2](https://cran.r-project.org/package=reshape2), [funrar](https://cran.r-project.org/package=funrar)

### Installation

```r
install.packages(c("tidyverse", "vegan", "ape", "nlme", "cowplot",
                   "RColorBrewer", "ggpubr", "gridExtra", "reshape2",
                   "vroom", "phytools", "corHMM", "phylolm", "smplot2", "funrar"))

# Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("phyloseq", "decontam"))

# microViz
install.packages("microViz", repos = c(davidbarnett = "https://david-barnett.r-universe.dev",
                                        getOption("repos")))
```

---

## Repository Structure

```
SB_Pipeline/
├── README.md
├── data/
│   ├── raw/              # Input files — download from Dryad (see Data section)
│   └── processed/        # Intermediate outputs generated by each script
├── figures/
│   ├── raw/              # PDF figures produced by the analysis scripts
│   └── final/            # Polished figures for publication
└── scripts/
    ├── 01_Decontam_and_Filtering.Rmd        # global dataset, run in order
    ├── 02_Microbiome_Analysis.Rmd
    ├── 03_qPCR_and_AbsAbundance.Rmd
    └── CostaRica_Microbiome_Analysis.Rmd    # Costa Rica dataset, standalone
```

---

## Usage

### Running the pipeline

Set the working directory to the **repository root** before knitting each script:

```r
# Option 1 — from R console:
setwd("path/to/SB_Pipeline")
rmarkdown::render("scripts/01_Decontam_and_Filtering.Rmd")
rmarkdown::render("scripts/02_Microbiome_Analysis.Rmd")
rmarkdown::render("scripts/03_qPCR_and_AbsAbundance.Rmd")

# The Costa Rica script is standalone — it can be knitted at any point,
# with or without having run 01–03:
rmarkdown::render("scripts/CostaRica_Microbiome_Analysis.Rmd")

# Option 2 — from RStudio:
# Open each .Rmd file and use: Session > Set Working Directory > To Project Directory
# Then click Knit
```

### Key parameters

| Parameter | Value | Script |
|-----------|-------|--------|
| Contaminant prevalence threshold | 0.5 | 01 |
| Contaminant load filter | >25% | 01 |
| 16S region | V4 | — |
| PCA transformation | CLR (genus level) | 02 |
| PGLS correlation structure | Brownian motion | 02, 03 |
| Rarefaction depth | 2,500 reads | Costa Rica |
| *Gilliamella* presence cutoff | >1% per individual | Costa Rica |

---

## Input Data

Input tables are deposited in **Dryad**: [10.5061/dryad.0k6djhbhk](https://doi.org/10.5061/dryad.0k6djhbhk). Raw sequencing
reads are deposited separately in the **European Nucleotide Archive** under study accession
[PRJEB97714](https://www.ebi.ac.uk/ena/browser/view/PRJEB97714).

Download the following files from Dryad and place them in `data/raw/` before running the
pipeline.

**Global dataset (scripts 01–03):**

| File | Description |
|------|-------------|
| `OTU_table_nc.tsv` | DADA2 ASV table (16S V4, negative controls removed) |
| `Orb_Tax_table.txt` | Taxonomy table with manual LCA corrections for *Neisseriaceae* and *Orbaceae* |
| `metadata_table.txt` | Sequencing run metadata, including the negative controls `decontam` needs |
| `meliponini5genes.nex` | Five-gene *Meliponini* phylogeny (NEXUS format) |
| `qPCR_All_Triplicates_WB.csv` | qPCR triplicates (one bee abdomen per sample); `;`-delimited, decimal comma |

**Costa Rica dataset (`CostaRica_Microbiome_Analysis.Rmd`):**

| File | Description |
|------|-------------|
| `CostaRica_ASV_table.tsv` | ASV table exported from QIIME 2 (1,928 ASVs × 191 samples) |
| `CostaRica_taxonomy.tsv` | SILVA taxonomy with classifier confidence |
| `CostaRica_metadata.tsv` | Specimen records: colony, locality, coordinates, elevation |

The collection metadata used by script 01 (`MappingFile_Meliponini_Claus.txt`) is a
third-party database that is not redistributed. Its merged result is provided as
`metadata_2025.txt`, so the merge chunk in script 01 can be skipped.

---

## Output Data

Key outputs generated by the pipeline:

| File | Description | Generated by |
|------|-------------|--------------|
| `data/processed/phyloseqOBJ.rds` | Filtered phyloseq object | 01 |
| `data/processed/metadata_2025.txt` | Merged metadata table | 01 |
| `data/processed/alpha_table.rds` | Alpha diversity metrics per sample | 02 |
| `data/processed/metadata_symbionts.rds` | Sample metadata with symbiont relative abundances | 02 |
| `data/processed/discrete_*.rds` | Discrete trait matrices for ancestral reconstruction | 02 |
| `data/processed/estimated_abs_abundance_bySpp.tsv` | Absolute symbiont abundance per species | 03 |
| `data/processed/estimated_abs_abundance_byGenus.tsv` | Absolute symbiont abundance per bee genus | 03 |
| `figures/raw/*.pdf` | All publication-ready figures | 02, 03 |

---

## Contributors

- **Nickole Villabona** — Pipeline development and analysis

## Contact

For questions or issues, please open an issue on this repository or contact:
- Nickole Villabona: [nvillabo@uci.edu](mailto:nvillabo@uci.edu) — University of California, Irvine

---
