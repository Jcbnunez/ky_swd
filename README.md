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
9. [Rate of phenotypic change](https://github.com/Jcbnunez/ky_swd/tree/main/12.0.Haldane_Analysis): CT<sub>min</sub> change in haldanes, within vs across growing seasons

### Genomic signals of adaptation
10. [Seasonal and thermal genome scans](https://github.com/Jcbnunez/ky_swd/tree/main/06.0.BayPass_analyses): BayPass C2, XtX and environment/trait Bayes factors; seasonal outlier windows; allele-frequency trajectories (Figure 3)
11. [Chromosome-level enrichment](https://github.com/Jcbnunez/ky_swd/tree/main/11.0.Enrichement_of_BayPass_Genomewide): thermal outliers within seasonal regions, by chromosome
12. [GO enrichment of outliers](https://github.com/Jcbnunez/ky_swd/tree/main/07.0.GOWINDA): GOwinda enrichment of seasonal and thermal outlier SNPs
13. [Gene expression (RNA-seq, LX28)](https://github.com/Jcbnunez/ky_swd/tree/main/10.0.RNAseq_coldtolerance_Triple_Coloc): cold-exposure differential expression, GO enrichment, and overlap with seasonal outliers

### Adaptation and invasion
14. [Seasonality–invasion co-localization](https://github.com/Jcbnunez/ky_swd/tree/main/09.0.Colocalization_w_Camus_et_al_2024): overlap of Kentucky seasonal and thermal signals with the worldwide invasion scans of Camus *et al.* 2024 (Figure 4)

## Notes
- **Running the scripts:** most of them were written for the UVM VACC cluster (SLURM), and paths are hard-coded at the top of each one. Edit them to match your system.
- **Shared reference files:** the *IsoJap1* genome (NCBI GCF_043229965.1), the VEP annotation and the BayPass results are used across folders, as described in each folder's README.
- **Older code:** [`deprecated/`](https://github.com/Jcbnunez/ky_swd/tree/main/deprecated) holds earlier versions of the scripts that were not used for the final results.
