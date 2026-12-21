# Spatio-temporal differentiation (F<sub>ST</sub>) and overwintering

These R scripts measure how much the Kentucky *D. suzukii* samples differ genetically from one another over time and space, using pairwise F<sub>ST</sub>. The main questions are:

- **Time:** within each Kentucky site (Berea and Lexington), is differentiation greater between years, across a winter, than within a growing season?
- **Space:** how does differentiation between the two Kentucky sites compare with differentiation between Kentucky and Virginia (Charlottesville), and how does F<sub>ST</sub> scale with geographic distance across North America?

All F<sub>ST</sub> values are computed with poolfstat (`compute.pairwiseFST`, ANOVA method) on Pool-Seq allele counts. Each sample pair is counted once, and self-comparisons are dropped.

## Files

| Script | What it does | Main inputs | Outputs |
|:--|:--|:--|:--|
| `1.Spatio_Temporal_FST_Sep2026.R` | Pairwise F<sub>ST</sub> among North American samples (KY20 excluded), using 50,000 randomly drawn autosomal SNPs. Each pair is annotated with the distance between sites (km), the days and years between collections, and the two cities. Compares F<sub>ST</sub>/(1−F<sub>ST</sub>) within and between years at each Kentucky site, between Kentucky and Virginia, and against geographic distance (one point per city pair, using medians). | `swd.metadata.txt`, `all.pooldata.new.rds`, `snp_info.Rdata` | `time_fst.pdf`, `spac_fst_short.pdf`, `spac_fst_long.pdf`, and the combined three-panel `spac_fst.pdf` |
| `2.ky_fst_analysis.R` | Builds random-allele PCAs (all samples, North America) and pairwise F<sub>ST</sub> tables for three sample sets, filtering SNPs to MAF ≥ 0.05 and coverage of 10–150× per pool: (i) Kentucky, (ii) Virginia, and (iii) Kentucky and Virginia together. Each pair is annotated with city, date, year, fruit type and days apart; KY + VA pairs are also labeled within Kentucky, within Virginia, or between states. KY11, KY17 and KY20 are left out of the Kentucky sets. | `swd.metadata.txt`, `auto.pooldata.new.rds` | `pca.all.Rdata`, `pca.Name.Rdata`, `fst.matrix.meta.ky.exc201711.Rdata`, `fst.matrix.meta.va.Rdata`, `fst.matrix.meta.kyva.exc201711.Rdata`, `PCA.coords.kyva.exc201711.Rdata`, `pca.ran.kyva.exc201711.Rdata` |
| `3.ky_fst_graphs.R` | Figures and tests from the objects saved by Script 2: worldwide and North American PCAs and PC1 maps; F<sub>ST</sub> against days apart for each site pair, with linear models (panel a); within-season vs overwinter F<sub>ST</sub> at each site, with Wilcoxon tests (panel b); within-Kentucky vs Kentucky–Virginia F<sub>ST</sub> (panel c); and the KY + VA PCA, with PC7 against collection date (panel d) | `.Rdata` files from Script 2 | In `plots/`: `glob_pca12.pdf`, `glob_pc1_map.pdf`, `name_pca12.pdf`, `name_pc1_map.pdf`, `fst_slope_ky.pdf`, `fst_month_ky.pdf`, `fst_box_ky.pdf`, `fst_box_kyva.pdf`, `PCA12_kyva.pdf`, `PCA_year_kyva.pdf` |

## Run order

```
Rscript 2.ky_fst_analysis.R   # on the cluster: computes PCAs and FST tables
Rscript 3.ky_fst_graphs.R     # figures from the saved .Rdata objects (set in_dir at the top)
Rscript 1.Spatio_Temporal_FST_Sep2026.R   # standalone: distance and time analysis across North America
```

## Requirements

R packages: `poolfstat`, `tidyverse`, `magrittr`, `data.table`, `reshape2`, `geosphere`, `patchwork`, `rnaturalearth`, `rnaturalearthdata` and `sf`.

Input paths are hard-coded at the top of each script. Script 3 reads from and writes to the folder set in `in_dir`. Edit them to match your system.
