# Genome scans for seasonal and thermal adaptation (BayPass)

These R scripts explore the BayPass genome scans of the Kentucky *D. suzukii* Pool-Seq samples. They look for SNPs whose allele frequencies:

- **Track the seasons:** differ consistently between early- and late-season samples (the contrast statistic, C2).
- **Are unusually differentiated among samples:** overall differentiation (XtX).
- **Covary with the environment or a trait:** Bayes factors for the number of hot days (proportion of days above 32 °C, "T32") and for cold tolerance (CT<sub>min</sub>).

The scripts combine these scans to find candidate regions and genes, test whether certain kinds of variants (by VEP consequence, or by chromosome) are over-represented among the outliers, and follow the allele frequencies of candidate SNPs through the seasons and years.

BayPass itself was run upstream (see *Genomic Data Processing and BayPass Input*). These scripts start from its output.

> **Note:** Much of this folder is exploratory. The scripts were written as working notebooks while the analysis developed, so they include intermediate checks, alternative thresholds and results noted in comments. Scripts 1.0–3.0 cover the first round of exploration; Scripts 4.0–8 contain the revised analyses and figures.

## Files

| Script | Goal |
|:--|:--|
| `1.0.ExploreBayPass.MG.R` | First exploration of the BayPass results: builds the C2, XtX and BF (CT<sub>min</sub>, T32) tables from the cached BayPass output; finds outlier regions with the local-score (Lindley) approach; tests whether outliers are enriched for particular variant consequences or chromosomes; finds where C2 and XtX outlier windows overlap; and follows candidate allele frequencies through time (correlation with Julian day at each site). Saves the combined table `C2_BFct_BFT_df.allAnalyses.Rdata` used by later scripts. |
| `2.plot_trajectory_genes.R` | Allele-frequency trajectories of the top C2 SNPs across time points and years, and correlations between the allele frequencies of the CT<sub>min</sub> + T32 candidate SNPs and CT<sub>min</sub> and hot days (first version) |
| `3.0.Explore_C2_Ctmin_T_combined.R` | Compares outliers across the scans: overlap between the CT<sub>min</sub> and T32 Bayes factors and with the top C2 hits (Fisher tests), and exports SNP lists for gene annotation and GO enrichment |
| `4.0.Dec2025_BayPass_revisit.r` | Revision: stricter Bayes-factor threshold (BF ≥ 15) for CT<sub>min</sub> and T32 outliers, their overlap, and a plot of BF for T32 against BF for CT<sub>min</sub> |
| `5.Revision_detremine_Significance_with_Lindley.R` | Revision: defines seasonal (C2) outlier windows with the Lindley process, tests which variant consequences are enriched in them, and runs a PCA of the Kentucky samples on the seasonal SNPs, relating it to collection date and temperature. Saves the PCA data used for Figure 3. |
| `6.MakeFigure3.R` | Builds the lower panels of Figure 3: PCA of the seasonal SNPs colored by Julian day, PC1 against collection date and temperature, and overlap between seasonal and BayPass outliers and differentially expressed genes (RNA-seq) |
| `7.plot_trajectory_genes.R` | Revision: seasonal allele-frequency trajectories (early, mid and late season) for seasonal outlier SNPs in the top RNA-seq candidate genes, related to CT<sub>min</sub> |
| `8.MakeSuppFigures.R` | Supplementary figures: genome-wide Bayes factors for T32 and for CT<sub>min</sub>, with the top genes labeled |

## Main inputs

- **Pool-Seq data and sample information:** `all.pooldata.new.rds` (poolfstat object), `snp_info.Rdata`, `swd.metadata.txt`.
- **VEP variant annotations:** `annots.flt.Rdata`.
- **Phenotypes and weather:** CT<sub>min</sub> phenotypes (`Means_CT_min_FINAL.csv`) and sliced weather data (from the weather-regression folder).
- **Candidate-gene and expression tables made outside these scripts:** `Top Genes in C2_SNPs.tsv`, `gene_result.ctminT32.txt` and `lx28.diff.outliers.Rdata` (RNA-seq differential expression).

## Requirements

R packages: `poolfstat`, `data.table`, `tidyverse`, `magrittr`, `foreach`, `forcats`, `reshape2`, `gmodels`, `ggrepel` and `patchwork`, plus `baypass_utils.R` from the [BayPass](https://forgemia.inra.fr/mathieu.gautier/baypass_public) distribution (for `compute.local.scores()`).

Paths are hard-coded, some relative and some absolute. Edit them to match your system.
