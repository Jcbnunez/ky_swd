# Population structure (PCA) and sampling maps

These R scripts describe how genetic variation is structured across the *D. suzukii* Pool-Seq samples, at three scales: worldwide, North America and Kentucky. They also map where and when the samples were collected.

## Files

| Script | What it does | Main inputs | Outputs |
|:--|:--|:--|:--|
| `1.make_pca.R` | Random-allele PCAs (poolfstat) on autosomal SNPs with MAF ≥ 0.05, at three scales: (i) all samples, (ii) North American samples and (iii) Kentucky samples only. KY11 and KY20 are left out of (ii) and (iii). Tests whether the Kentucky PCs correlate with collection year. A second PCA, built with FactoMineR from allele frequencies in the GDS file (biallelic SNPs on 2L, 2R and 3, no missing data, mean depth > 45), is tested against year and fruit type for wild-caught samples. | `swd.metadata.txt`; `auto.pooldata.new.rds` (poolfstat object); `SWD_KY.PoolSeq.PoolSNP.001.5.ORCC.gds` | `PCA_world_12.pdf`, `SAMP_PC1_map.pdf`, `PCA_NAme_12.pdf`, `PCA_NAme_34.pdf`, `KY_PC6_year.pdf`, `KY_PC7_year.pdf`, `PCA_AF_dim67_year.pdf`, `PCA_AF_dim67_linear.pdf`, `PCA_AF_dim9_12_fruit.pdf` |
| `2.make_map.R` | Draws a world map of the sampling sites, colored by range (native or invasive), and plots collection dates by province | `swd.metadata.txt` | `SAMP.map.png`, `semi.dates.png` |

The two scripts don't depend on each other and can be run in either order.

## Figures

- **Worldwide PCA:** PC1 vs PC2, colored by continent (`PCA_world_12.pdf`), plus a map of each sample's PC1 score (`SAMP_PC1_map.pdf`).
- **North America PCA:** PC1 vs PC2 and PC3 vs PC4, colored by state or province.
- **Kentucky PCA:** PC6 and PC7 against collection year, by city.
- **Allele-frequency PCA:** dimensions plotted against year and fruit type.

## Requirements

R packages: `poolfstat`, `SeqArray`, `FactoMineR`, `factoextra`, `data.table`, `tidyverse`, `magrittr`, `reshape2`, `vroom`, `foreach`, `rnaturalearth`, `rnaturalearthdata` and `sf`.

Input paths are hard-coded at the top of each script. Edit them to match your system.
