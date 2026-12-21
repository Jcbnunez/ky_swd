# CODE REPO: Adaptive tracking contributes to the invasion success of a global pest insect

This repository holds the code for the analyses of seasonal adaptation in Kentucky populations of the spotted-wing drosophila (*Drosophila suzukii*), sampled with Pool-Seq from 2020 to 2023, and of its links to cold tolerance, gene expression and the species' worldwide invasion. Each folder has its own README describing its scripts, inputs and outputs.

```mermaid
flowchart LR
    raw[("Pool-Seq reads<br/>KY 2020–2023")]
    pheno[("CTmin phenotypes")]
    wx[("NASA POWER weather")]
    rna[("RNA-seq<br/>LX28 cold exposure")]
    camus[("Invasion scans<br/>Camus et al. 2024")]

    subgraph GEN["Data generation"]
        A["00 · Read prep &<br/>contamination check"] --> B["01.0 · Mapping"]
        B --> C["01.1 · Mapping QC"]
        B --> D["01.2 · SNPs, pooldata<br/>& BayPass"]
    end

    subgraph POP["Structure & demography"]
        E["02 · PCA & maps"]
        F["03 · FST & overwintering"]
        G["05 · Demography (moments)"]
        H["08 · FST simulations"]
    end

    subgraph PHE["Phenotype & environment"]
        I["04 · Weather regressions"]
        J["12 · Haldanes"]
    end

    subgraph ADA["Genomic adaptation"]
        K["06 · BayPass scans<br/>(Fig. 3)"]
        L["11 · Chromosome enrichment"]
        M["07 · GOwinda"]
        N["10 · RNA-seq & triple coloc"]
    end

    O["09 · Seasonality × invasion<br/>(Fig. 4)"]

    raw --> A
    D --> E & F & G & K
    H -. "interprets" .-> F
    pheno --> I & J & K
    wx --> I
    I -. "T32 covariate" .-> K
    K --> L & M & N & O
    rna --> N
    camus --> O
```

## Data Generation Pipeline

0. [Read preparation and contamination check](https://github.com/Jcbnunez/ky_swd/tree/main/00.Prepare_data): merge sequencing runs, screen reads for contamination (CLARK) and trim (fastp)
1. [Mapping Pipeline](https://github.com/Jcbnunez/ky_swd/tree/main/01.0.Mapping_Pipeline): map reads to the *IsoJap1* assembly (bwa-mem2) and remove duplicates
2. [Mapping QC](https://github.com/Jcbnunez/ky_swd/tree/main/01.1.Qualimap): mapping quality reports (Qualimap)
3. [Genomic Data Processing & BayPass](https://github.com/Jcbnunez/ky_swd/tree/main/01.2.Generate_Genomic_Data_BayPass): SNP calling, Pool-Seq data objects and BayPass input/runs

## Analysis Pipeline

### Population structure and demography
4. [Population structure](https://github.com/Jcbnunez/ky_swd/tree/main/02.0.PCA_and_map): PCAs (worldwide, North America, Kentucky) and sampling maps
5. [Spatio-temporal F<sub>ST</sub> and overwintering](https://github.com/Jcbnunez/ky_swd/tree/main/03.0.Overwintering_Analysis): genetic differentiation within and across seasons, between sites, and with distance
6. [Demographic inference](https://github.com/Jcbnunez/ky_swd/tree/main/05.0.Demographic_moments): Kentucky–Virginia divergence, population sizes and migration (moments)
7. [F<sub>ST</sub> sensitivity simulations](https://github.com/Jcbnunez/ky_swd/tree/main/08.0.FST_simulations): SLiM simulations of how the strength of the winter bottleneck shapes seasonal and yearly F<sub>ST</sub>

### Phenotypes and environment
8. [Weather and cold tolerance](https://github.com/Jcbnunez/ky_swd/tree/main/04.0.Weather_Regressions): NASA POWER weather before each collection, related to CT<sub>min</sub> with mixed models and permutations
9. [Rate of phenotypic change](https://github.com/Jcbnunez/ky_swd/tree/main/12.0.Haldane_Analysis): within-season CT<sub>min</sub> change in haldanes under 14–16 generations per year (also the demo dataset; see below)

### Genomic signals of adaptation
10. [Seasonal and thermal genome scans](https://github.com/Jcbnunez/ky_swd/tree/main/06.0.BayPass_analyses): BayPass C2, XtX and environment/trait Bayes factors; seasonal outlier windows; allele-frequency trajectories (Figure 3)
11. [Chromosome-level enrichment](https://github.com/Jcbnunez/ky_swd/tree/main/11.0.Enrichement_of_BayPass_Genomewide): thermal outliers within seasonal regions, by chromosome
12. [GO enrichment of outliers](https://github.com/Jcbnunez/ky_swd/tree/main/07.0.GOWINDA): GOwinda enrichment of seasonal and thermal outlier SNPs
13. [Gene expression (RNA-seq, LX28)](https://github.com/Jcbnunez/ky_swd/tree/main/10.0.RNAseq_coldtolerance_Triple_Coloc): cold-exposure differential expression, GO enrichment, and overlap with seasonal outliers

### Adaptation and invasion
14. [Seasonality–invasion co-localization](https://github.com/Jcbnunez/ky_swd/tree/main/09.0.Colocalization_w_Camus_et_al_2024): overlap of Kentucky seasonal and thermal signals with the worldwide invasion scans of Camus *et al.* 2024 (Figure 4)

## Data
### Raw sequencing data (NCBI SRA)
| Data | Accession |
|:--|:--|
| Kentucky Pool-Seq (DNA) | [PRJNA1420419](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1420419) |
| Kentucky RNA-seq (LX28 cold exposure) | [PRJNA1526022](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1526022) |
| Virginia Pool-Seq (DNA) | [PRJNA728471](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA728471) |
| Previously published worldwide samples | see Table S2 for the accession of each sample |

### Processed datasets (Zenodo)
The processed data objects are on Zenodo at [https://doi.org/10.5281/zenodo.18520895](https://doi.org/10.5281/zenodo.18520895) (1.9 GB in total). With them, most analyses can be rerun from the analysis folders without remapping reads or rerunning BayPass.

| File | Size | Contents | Made in | Used in |
|:--|:--|:--|:--|:--|
| `DatasetS1.all.pooldata.new.rds` | 1.2 GB | `poolfstat` pooldata object with allele counts and read depths for all Pool-Seq samples | `01.2` | `02.0`, `03.0`, `05.0`, `06.0` |
| `DatasetS2.C2_BFct_BFT_df.Invasion.allAnalyses.Rdata` | 394.5 MB | Per-SNP BayPass results (seasonal C2, Bayes factors for CT<sub>min</sub> and temperature) merged with the invasion scans of Camus *et al.* 2024 | `06.0`, `09.0` | `07.0`, `09.0`, `10.0`, `11.0` |
| `DatasetS3.LindleyObject.c2.ls.xi2.Rdata` | 30.5 MB | Local-score (Lindley process, ξ = 2) results for the seasonal C2 scan, including the outlier windows | `06.0` | `09.0`, `10.0`, `11.0` |
| `DatasetS4.RNA.DiffExp.LX28_full.Rdata` | 567.6 kB | DESeq2 differential expression results for LX28 cold exposure | `10.0` | `10.0` |
| `Other1.annots.flt.Rdata` | 125.7 MB | Filtered SNP annotations (Ensembl VEP) | `01.2` | `06.0`, `09.0`, `10.0` |
| `Other2.gtf_gowind.swd.gtf` | 69.1 MB | *D. suzukii* gene annotation (GTF) formatted for GOwinda | `07.0` | `07.0` |
| `Other3.parsed_go_named.SWD.funcassione.txt` | 716.4 kB | Gene-to-GO-term table for *D. suzukii* used by GOwinda | `07.0` | `07.0` |

### Small input files in this repository
- `12.0.Haldane_Analysis/Mean_CT_SD_CT_haldane.txt`: CT<sub>min</sub> summary statistics per collection (the demo dataset)
- `05.0.Demographic_moments/VA_KY_pairs.txt`: the Kentucky–Virginia sample pairs for the moments runs
- Other metadata (sample tables, phenotype files) are described in each folder's README.

## Software

### R environment
All R analyses use **R 4.5.1** with **Bioconductor 3.22**. To install every R package used in this repository and record their versions, run this from the repository root:

```bash
Rscript install_R_packages.R
```

This writes `R_package_versions.txt`. The full script ([`install_R_packages.R`](install_R_packages.R)) is shown below:

<details>
<summary>Show the R install script</summary>

```r
### ky_swd: install and record the R environment
### Tested target: R 4.5.1 with Bioconductor 3.22

## ---- packages used across the repository ----
cran_pkgs <- c(
  # data handling and plotting
  "data.table", "tidyverse", "magrittr", "reshape2", "lubridate", "foreach",
  "patchwork", "viridis", "ggrepel", "ggbeeswarm", "gmodels", "psych",
  # maps and distances
  "rnaturalearth", "rnaturalearthdata", "sf", "geosphere",
  # population genomics
  "poolfstat", "FactoMineR", "factoextra",
  # phenotypes, weather and statistics
  "lme4", "lmerTest", "car", "emmeans", "nlme", "tseries", "nasapower",
  # installers and environment
  "remotes", "renv", "BiocManager"
)
bioc_pkgs   <- c("SeqArray", "DESeq2", "topGO", "GO.db")
github_pkgs <- c(genomalicious = "j-a-thia/genomalicious")

## ---- install anything missing ----
installed <- rownames(installed.packages())

new_cran <- setdiff(cran_pkgs, installed)
if (length(new_cran)) install.packages(new_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
new_bioc <- setdiff(bioc_pkgs, installed)
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

for (p in names(github_pkgs)) {
  if (!p %in% rownames(installed.packages())) remotes::install_github(github_pkgs[[p]])
}

## ---- record versions ----
pkgs <- c(cran_pkgs, bioc_pkgs, names(github_pkgs))

data.frame(
  package = pkgs,
  version = sapply(pkgs, function(p)
    tryCatch(as.character(packageVersion(p)), error = function(e) "not installed"))
) -> pkg_versions

cat(R.version.string, "\n")
cat("Bioconductor", as.character(BiocManager::version()), "\n")
print(pkg_versions, row.names = FALSE)

write.table(pkg_versions, file = "R_package_versions.txt",
            quote = FALSE, sep = "\t", row.names = FALSE)

## ---- lock the environment (optional; writes renv.lock) ----
# renv::init(bare = TRUE)
# renv::snapshot(packages = pkgs)
```
</details>

### Command-line and Python tools
Most of these tools can be installed from conda with [`environment.yml`](environment.yml):

```bash
conda env create -f environment.yml
conda activate ky_swd
```

| Step | Software | Version | Used in |
|:--|:--|:--|:--|
| Read curation | fastp | 0.23.4 | `00` |
| Read curation | [CLARK](http://clark.cs.ucr.edu/) † | 1.3.0.0 | `00` |
| Mapping | BWA-MEM2 | 2.2.1 | `01.0` |
| BAM processing | SAMtools | 1.19 (RNA-seq: 1.19.2) | `01.0`, `10.0` |
| Mapping QC | Qualimap | 2.2.1 (RNA-seq: 2.3) | `01.1`, `10.0` |
| Coverage | mosdepth | 0.3.6 | `01.2` |
| Variant calling | FreeBayes | 1.3.10 | `01.2` |
| VCF handling | BCFtools | 1.19 | `01.2` |
| Variant annotation | SnpEff | 5.4 | `01.2` |
| Variant annotation | Ensembl VEP | 116 | `01.2` |
| Motif comparison | Tomtom (MEME Suite) | 5.5.9 | `06.0` |
| Genome scans | [BayPass](https://forgemia.inra.fr/mathieu.gautier/baypass_public) † | 3.0 (incl. `baypass_utils.R`) | `01.2`, `06.0`, `09.0`, `10.0`, `11.0` |
| GO enrichment (SNPs) | [GOwinda](https://sourceforge.net/projects/gowinda/) † | 1.12 | `07.0` |
| Demographic inference | moments | 1.6.1 | `05.0` |
| Demographic inference | dadi | 2.x | `05.0` |
| Forward simulations | SLiM | 4.3 | `08.0` |
| Coalescent simulations | msprime | 1.4.5 | `08.0` |
| RNA-seq QC | FastQC / MultiQC | 0.12.1 / 1.15 | `10.0` |
| RNA-seq trimming | Trimmomatic | 0.39 | `10.0` |
| RNA-seq mapping | HISAT2 | 2.2.1 | `10.0` |
| Gene counts | featureCounts (Subread) | 2.0.8 | `10.0` |

† Not available through conda; install from the linked site.

## System requirements
- **Operating systems:** tested on Linux (University of Vermont VACC high-performance computing cluster) and macOS.
- **Software:** R 4.5.1 with Bioconductor 3.22, plus the command-line and Python tools listed above, with the versions used in this study. A complete list of R package versions is written by `install_R_packages.R` (`R_package_versions.txt`).
- **Hardware:** read processing, mapping, variant calling, BayPass, demographic inference and RNA-seq mapping (folders `00`, `01.0`–`01.2`, `05.0`, `06.0` and `10.0`) were run on a Linux high-performance computing cluster with the SLURM scheduler; these steps need substantial memory (up to 80 GB per job) and storage for raw sequencing data. All other analyses, including the demo, run on a standard desktop or laptop computer; no non-standard hardware is required for them.

## Installation
1. Clone the repository: `git clone https://github.com/Jcbnunez/ky_swd.git`
2. Install the R packages: `Rscript install_R_packages.R`
3. Install the command-line and Python tools: `conda env create -f environment.yml`. CLARK, BayPass and GOwinda are installed separately from the linked sites.

**Typical install time** on a standard desktop computer: about 20–30 minutes for the R packages and 10–20 minutes for the conda environment.

## Demo
The haldane analysis (`12.0.Haldane_Analysis`) runs on a small dataset included in the repository (`Mean_CT_SD_CT_haldane.txt`; CT<sub>min</sub> means, SDs and sample sizes for 19 Kentucky collections) and needs only R:

```bash
cd 12.0.Haldane_Analysis
Rscript 1.Run_haldane_analysis.R
```

**Expected output:**
- `haldanes_within_14_15_16.txt`: haldanes for the 11 within-season intervals, under 14, 15 and 16 generations per year
- `haldane_within_14_15_16.pdf`: the figure (Fig. S3)
- Printed to the console: mean |h| of 0.26, 0.24 and 0.23 (14, 15 and 16 generations per year); Fisher's combined test of change versus sampling error, χ²<sub>22</sub> = 81.5, P = 9.2 × 10⁻⁹; Kruskal–Wallis test of generation-time assumption, P = 0.62

**Expected run time:** under 1 minute on a standard desktop computer.

## Instructions for use and reproduction
- **Running the analyses on your data:** each folder has its own README describing what its scripts do, their inputs and outputs, the order in which to run them, and the paths to edit. Most scripts have hard-coded paths at the top; change these to your own data and output locations.
- **Reproducing the results in the manuscript:** there are two starting points (see [Data](#data)). To rerun everything, download the reads from the SRA and run the folders in pipeline order: data generation (`00`–`01.2`), then the analysis folders. To skip the cluster steps, download the processed objects from Zenodo and start from the analysis folders; most of these run on a desktop computer. Each folder's README names the figures and tables it makes.

## License
This code is released under the MIT License (see [`LICENSE`](LICENSE)).

## Notes
- **Running the scripts:** most of them were written for the UVM VACC cluster (SLURM), and paths are hard-coded at the top of each one. Edit them to match your system.
- **Shared reference files:** the *IsoJap1* genome (NCBI GCF_043229965.1), the VEP annotation and the BayPass results are used across folders, as described in each folder's README.
- **Older code:** [`deprecated/`](https://github.com/Jcbnunez/ky_swd/tree/main/deprecated) holds earlier versions of the scripts that were not used for the final results.
