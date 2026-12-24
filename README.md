# Stingless bee gut microbiome and group size

Analysis code for:

> Villabona, N. A., Vazquez, A., Schlauch, J., Rasmussen, C., Joyce, R., Martinez, C. M., & Hammer, T. J. Gain and loss of gut symbionts during stingless bee diversification is linked to host group size. *Proceedings of the Royal Society B* (accepted).

The code is archived at Zenodo: [10.5281/zenodo.25510425](https://doi.org/10.5281/zenodo.25510425). This DOI always points to the latest release; the version used for the paper is v1.0.1.

## Overview

The code processes 16S rRNA V4 amplicon data from stingless bee (Meliponini) guts, estimates absolute bacterial abundance with qPCR, and uses phylogenetic comparative methods to test whether gut symbionts change with host colony size.

The paper uses two separate datasets, and each has its own scripts:

- Global dataset: samples `M001` to `M187`, 50 species from 15 countries. Only this dataset has colony-size data, qPCR data and a match to the phylogeny. Scripts 01, 02 and 03.
- Costa Rica dataset: samples `J97` to `J287`, 5 species from 9 colonies, with many bees per species and per colony. Script `CostaRica_Microbiome_Analysis.Rmd`.

The two datasets were sequenced and processed separately. Their ASV IDs cannot be compared, so the datasets are never combined.

## Scripts

### Global dataset

Run the three R Markdown scripts in order. Each one reads from `data/raw/` or `data/processed/` and writes to `data/processed/` and `figures/raw/`.

```
01_Decontam_and_Filtering.Rmd   →   02_Microbiome_Analysis.Rmd   →   03_qPCR_and_AbsAbundance.Rmd
```

`01_Decontam_and_Filtering.Rmd`
- Identifies contaminant ASVs with the prevalence method in [decontam](https://github.com/benjjneb/decontam) (threshold 0.5) and removes samples with more than 25% contaminant reads.
- Joins the sequencing metadata to the collection records (Rasmussen & Cameron 2010).
- Writes `OTUs_AbsAbun.tsv`, `metadata_2025.txt`, `contamdf.prev05.rds` and `muestras_a_eliminar.rds`.

`02_Microbiome_Analysis.Rmd`
- Rarefies to 2,500 reads per sample.
- Alpha diversity (Shannon index and richness) and its PGLS against colony size.
- Community composition: CLR PCA ([microViz](https://david-barnett.github.io/microViz/)), Bray-Curtis PCoA and PERMANOVA by region ([vegan](https://vegandevs.github.io/vegan/)), composition barplots.
- Symbiont relative abundance by bee genus.
- Phylogenetic comparative methods for *Snodgrassella*, *Gilliamella*, *Lactobacillus* and *Commensalibacter*: PGLS of relative abundance on colony size, phylogenetic logistic regression of presence/absence on colony size ([phylolm](https://cran.r-project.org/package=phylolm)), Pagel's test of correlated evolution, phylogenetic ANOVA, ancestral state reconstruction and stochastic character mapping ([corHMM](https://github.com/thej022214/corHMM), [phytools](https://github.com/liamrevell/phytools)), and Blomberg's K.
- Writes `phyloseqOBJ.rds`, `alpha_table.rds`, `metadata_symbionts.rds`, `pruned_tree.rds`, `discrete_*.rds` and `unique_all_avg.rds`.

`03_qPCR_and_AbsAbundance.Rmd`
- Averages the qPCR triplicates, calculates 16S rRNA gene copies per bee abdomen and removes samples with very low DNA.
- Absolute symbiont abundance: relative abundance multiplied by total 16S copies per bee abdomen.
- Absolute abundance by bee genus, phylogenetic ANOVA of bacterial load and PGLS of absolute abundance on colony size.
- Writes `qpcr_filtered.rds`, `estimated_abs_abundance_bySpp.tsv` and `estimated_abs_abundance_byGenus.tsv`.

### Costa Rica dataset

`CostaRica_Microbiome_Analysis.Rmd` runs on its own and does not need scripts 01 to 03. It builds the `phyloseq` object directly from the three Costa Rica tables in Dryad. As for the global dataset, the ASV table was produced with DADA2 in QIIME 2 and exported for analysis in R.

- Taxonomy cleaning, including manual lowest-common-ancestor corrections and a fix for the SILVA misspelling "Giliamella".
- Rarefaction curves; rarefies to 2,500 reads per sample.
- Composition by species and family.
- Bray-Curtis PCoA and CLR PCA for all species and for each species by colony, with PERMANOVA and `betadisper` checks.
- *Gilliamella* presence or absence in each *T. angustula* bee (1% relative-abundance cutoff).
- Shannon diversity accumulation across bees, symbiont mirror histograms and a sampling map.
- Writes `figures/raw/FigS2_ordination.pdf`, `figures/raw/FigS3_shannon_diversity.pdf` and `figures/raw/FigS4_symbiont_mirror_log.pdf`.

## Data

Input tables are in Dryad ([10.5061/dryad.0k6djhbhk](https://doi.org/10.5061/dryad.0k6djhbhk)). Raw reads are in the European Nucleotide Archive, study [PRJEB97714](https://www.ebi.ac.uk/ena/browser/view/PRJEB97714).

Download these files from Dryad and place them as follows:

| File | Folder | Used by |
|---|---|---|
| `OTU_table_nc.tsv` | `data/raw/` | 01 |
| `Orb_Tax_table.txt` | `data/raw/` | 01, 02 |
| `metadata_table.txt` | `data/raw/` | 01 |
| `metadata_2025.txt` | `data/processed/` | 02 |
| `meliponini5genes.nex` | `data/raw/` | 02 |
| `metadata_table_updated.tsv` | `data/raw/` | 03 |
| `qPCR_All_Triplicates_WB.csv` | `data/raw/` | 03 |
| `CostaRica_ASV_table.tsv` | `data/raw/` | Costa Rica |
| `CostaRica_taxonomy.tsv` | `data/raw/` | Costa Rica |
| `CostaRica_metadata.tsv` | `data/raw/` | Costa Rica |

Script 01 joins the sequencing metadata to a collection database that is not shared here. The result of that join is `metadata_2025.txt`, so skip that chunk in script 01 and put `metadata_2025.txt` in `data/processed/`, where script 02 reads it.

## Running the analyses

Knit each script from the repository root:

```r
setwd("path/to/SB_Pipeline")
rmarkdown::render("scripts/01_Decontam_and_Filtering.Rmd")
rmarkdown::render("scripts/02_Microbiome_Analysis.Rmd")
rmarkdown::render("scripts/03_qPCR_and_AbsAbundance.Rmd")
rmarkdown::render("scripts/CostaRica_Microbiome_Analysis.Rmd")
```

In RStudio, set Session > Set Working Directory > To Project Directory before clicking Knit.

The PDFs in `figures/raw/` are the panels of the paper figures. Some main figures were assembled and edited outside R from these panels. `figures/raw/make_Fig1_tworows.R` draws the two-row version of the Fig. 1 barplot; run it from the repository root after script 02.

Main parameters:

| Parameter | Value | Script |
|---|---|---|
| Contaminant prevalence threshold | 0.5 | 01 |
| Maximum contaminant reads per sample | 25% | 01 |
| Rarefaction depth | 2,500 reads | 02, Costa Rica |
| PCA transformation | CLR, genus level | 02, Costa Rica |
| PERMANOVA permutations | 999 | 02 |
| Tree made ultrametric with `chronos()` | lambda = 1 | 02 |
| PGLS correlation structure | Brownian motion (`corBrownian`) | 02, 03 |
| Presence/absence threshold | 0.1% mean relative abundance per species | 02 |
| Phylogenetic ANOVA simulations | 1,000 | 02, 03 |
| *Gilliamella* presence in individual bees | >1% relative abundance | Costa Rica |

## Requirements

Analyses were run in R 4.5.2 on macOS; `sessionInfo.txt` lists all package versions. No computing cluster is needed.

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

## Repository structure

```
SB_Pipeline/
├── README.md
├── CITATION.cff
├── sessionInfo.txt
├── data/
│   ├── raw/          # input files from Dryad
│   └── processed/    # files written by the scripts
├── figures/
│   └── raw/          # PDF figures written by the scripts
└── scripts/
    ├── 01_Decontam_and_Filtering.Rmd
    ├── 02_Microbiome_Analysis.Rmd
    ├── 03_qPCR_and_AbsAbundance.Rmd
    └── CostaRica_Microbiome_Analysis.Rmd
```

## Contact

Nickole Villabona, University of California, Irvine: [nvillabo@uci.edu](mailto:nvillabo@uci.edu). Questions about the code can also be opened as issues in this repository.
