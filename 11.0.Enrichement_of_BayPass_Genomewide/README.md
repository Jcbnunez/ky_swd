# Thermal outliers within seasonal regions, by chromosome

This short analysis asks whether the genomic regions that track the seasons in Kentucky are enriched for SNPs associated with temperature or cold tolerance, chromosome by chromosome.

## Files

| Script | What it does | Input | Output |
|:--|:--|:--|:--|
| `1.0.RunEnrichmentMetrics.R` | Defines the Kentucky seasonal windows with the local-score (Lindley) process on the C2 scan, one row per SNP. Then, for each chromosome (2L, 2R, 3, 4, X), uses Fisher's exact tests to ask whether SNPs inside those windows are more often T32 or CT<sub>min</sub> outliers (BayPass BF ≥ 15). | `C2_BFct_BFT_df.allAnalyses.Rdata` (from the BayPass folder) | `FETs_chrs.txt` (odds ratios, 95% CI, p-values), `FET_chrsplot.pdf` (log2 odds ratios by chromosome; chr4 not shown), `c2_xi2_manhattan.pdf` |

## Requirements

R packages: `tidyverse`, `magrittr`, `data.table` and `foreach`, plus `baypass_utils.R` from the [BayPass](https://forgemia.inra.fr/mathieu.gautier/baypass_public) distribution (for `compute.local.scores()`). The input path and the BF threshold are set at the top of the script.
