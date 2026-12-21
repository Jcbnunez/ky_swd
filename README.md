# CODE REPO: Adaptive tracking contributes to the invasion success of a global pest insect

This repository holds the code for the analyses of seasonal adaptation in Kentucky populations of the spotted-wing drosophila (*Drosophila suzukii*), sampled with Pool-Seq from 2020 to 2023, and of its links to cold tolerance, gene expression and the species' worldwide invasion. Each folder has its own README describing its scripts, inputs and outputs.

## Data Generation Pipeline

1. [Check for contamination](https://github.com/Jcbnunez/ky_swd/tree/main/0.Prepare_data): merge sequencing runs, screen reads for contamination (CLARK) and trim (fastp)
2. [Mapping Pipeline](https://github.com/Jcbnunez/ky_swd/tree/main/1.0.Mapping_Pipeline): map reads to the *IsoJap1* assembly (bwa-mem2) and remove duplicates
3. [Mapping QC](https://github.com/Jcbnunez/ky_swd/tree/main/1.1.Qualimap): mapping quality reports (Qualimap)
4. [Genomic Data Processing & BayPass](https://github.com/Jcbnunez/ky_swd/tree/main/1.2.Genomic_Data_Processing_and_BayPass_Input): SNP calling, Pool-Seq data objects and BayPass runs

## Analysis Pipeline

### Population structure and demography
5. [Population structure](https://github.com/Jcbnunez/ky_swd/tree/main/2.1.PCA_and_maps): PCAs (worldwide, North America, Kentucky) and sampling maps
6. [Spatio-temporal F<sub>ST</sub> and overwintering](https://github.com/Jcbnunez/ky_swd/tree/main/2.2.FST_overwintering): genetic differentiation within and across seasons, between sites, and with distance
7. [F<sub>ST</sub> sensitivity simulations](https://github.com/Jcbnunez/ky_swd/tree/main/2.3.FST_bottleneck_sims): SLiM simulations of how the strength of the winter bottleneck shapes seasonal and yearly F<sub>ST</sub>
8. [Demographic inference](https://github.com/Jcbnunez/ky_swd/tree/main/2.4.Demography_moments): Kentucky–Virginia divergence, population sizes and migration (moments)

### Phenotypes and environment
9. [Weather and cold tolerance](https://github.com/Jcbnunez/ky_swd/tree/main/3.1.Weather_regressions): NASA POWER weather before each collection, related to CT<sub>min</sub> with mixed models and permutations
10. [Rate of phenotypic change](https://github.com/Jcbnunez/ky_swd/tree/main/3.2.Haldanes): CT<sub>min</sub> change in haldanes, within vs across growing seasons

### Genomic signals of adaptation
11. [Seasonal and thermal genome scans](https://github.com/Jcbnunez/ky_swd/tree/main/4.1.BayPass_adaptation): BayPass C2, XtX and environment/trait Bayes factors; seasonal outlier windows; allele-frequency trajectories (Figure 3)
12. [Chromosome-level enrichment](https://github.com/Jcbnunez/ky_swd/tree/main/4.2.Chromosome_enrichment): thermal outliers within seasonal regions, by chromosome
13. [GO enrichment of outliers](https://github.com/Jcbnunez/ky_swd/tree/main/4.3.GO_GOwinda): GOwinda enrichment of seasonal and thermal outlier SNPs
14. [Gene expression (RNA-seq, LX28)](https://github.com/Jcbnunez/ky_swd/tree/main/4.4.RNAseq_LX28): cold-exposure differential expression, GO enrichment, and overlap with seasonal outliers

### Adaptation and invasion
15. [Seasonality–invasion co-localization](https://github.com/Jcbnunez/ky_swd/tree/main/5.1.Invasion_colocalization): overlap of Kentucky seasonal and thermal signals with worldwide invasion scans (Figure 4)

## Notes
- **Running the scripts:** most of them were written for the UVM VACC cluster (SLURM), and paths are hard-coded at the top of each one. Edit them to match your system.
- **Shared reference files:** the *IsoJap1* genome (NCBI GCF_043229965.1), the VEP annotation and the BayPass results are used across folders, as described in each folder's README.