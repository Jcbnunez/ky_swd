# Co-localization of seasonal adaptation and invasion signals

These R scripts ask whether the genomic regions that track the seasons in Kentucky *D. suzukii* overlap the regions associated with the species' worldwide invasion. The Kentucky signals are the seasonal contrast C2 and the Bayes factors for cold tolerance (CT<sub>min</sub>) and hot days (T32). The invasion signals are BayPass C2 contrasts between native and invasive populations in North America and Europe, taken from Camus *et al.* 2024 (*Molecular Ecology*). The results make up Figure 4.

## Files

| Script | What it does | Main inputs | Outputs |
|:--|:--|:--|:--|
| `1.0.Updated.colocalization_test.VLindley.R` | Merges the Kentucky scans with the invasion scans, one row per SNP. Runs the local-score (Lindley) process to define significant windows for KY seasonality, North American invasion and European invasion, and flags each SNP as inside or outside each set of windows. The VEP annotation is added at the end. | `C2_BFct_BFT_df.allAnalyses.Rdata` (KY BayPass results), `res.baypass.pi_xtx_c2.rds` (invasion BayPass results), `annots.flt.Rdata` | `C2_BFct_BFT_df.Invsasion_outliers.allAnalyses.Rdata` (SNP table with all scans, outlier flags and annotation); `lindley.*.Rdata`; Manhattan plots (`c2-xi2.png`, `c2.invaAM-xi2.png`, `c2.invaEU-xi2.png`) |
| `1.1.Summarize_coloc_analyses.R` | Fisher tests, one row per SNP, for whether invasion outliers (North America or Europe) are enriched among KY seasonal outliers and among CT<sub>min</sub> and T32 outliers (BF ≥ 15). Also runs a PCA of worldwide samples (Asia, Europe, North America) on the SNPs that are both seasonal and North American invasion outliers. Tracks the top shared candidate (chrX:16,121,948) through the Kentucky seasons and across the world. | Output of 1.0, `all.pooldata.new.rds`, `snp_info.Rdata`, `swd.metadata.txt`, `Means_CT_min_FINAL.csv`, weather slices | `plots_invasion_seasonality_figure.Rdata` (enrichment results, PCA, allele frequencies) |
| `1.2.MakeFinalFigure.R` | Builds Figure 4: odds ratios of the enrichment tests, PCA of the shared outlier SNPs by range and collection month, seasonal trajectory of the candidate SNP colored by CT<sub>min</sub>, and a world map of its allele frequency | Outputs of 1.0 and 1.1 | `Figure4.allpnales.pdf`, `PCA.FINAL.pdf` |

## Run order

```
Rscript 1.0.Updated.colocalization_test.VLindley.R
Rscript 1.1.Summarize_coloc_analyses.R
Rscript 1.2.MakeFinalFigure.R
```

The output of 1.0 is also used by `8.MakeSuppFigures.R` in the BayPass folder.

## Requirements

R packages: `poolfstat`, `data.table`, `tidyverse`, `magrittr`, `foreach`, `gmodels`, `viridis`, `patchwork`, `rnaturalearth`, `rnaturalearthdata` and `sf`, plus `baypass_utils.R` from the [BayPass](https://forgemia.inra.fr/mathieu.gautier/baypass_public) distribution (for `compute.local.scores()`).

Input paths are hard-coded. Edit them to match your system.
