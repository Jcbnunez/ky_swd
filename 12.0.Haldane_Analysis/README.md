# Rate of phenotypic change in cold tolerance (haldanes)

This analysis measures how fast mean cold tolerance (CT<sub>min</sub>) changes between consecutive collections within a growing season at each Kentucky site, in haldanes (standard deviations per generation; Gingerich 1993). It also tests whether those changes exceed sampling error, and whether the results depend on the assumed number of generations per year.

## Files

| File | Description |
|:--|:--|
| `Mean_CT_SD_CT_haldane.txt` | CT<sub>min</sub> summary for each sequenced pool (Table S4): site (`Locality`: Berea or Lexington), mean and SD of CT<sub>min</sub>, pool ID (`Sequenced_pool`), collection date (m/d/yy) and number of flies phenotyped (`N`) |
| `1.Run_haldane_analysis.R` | Computes haldanes for every pair of consecutive collections within the same growing season (11 intervals: 5 at Berea, 6 at Lexington), under 14, 15 and 16 generations per year, runs the two tests below, and plots the results |
| `haldanes_within_14_15_16.txt` | Output: the haldane for every interval under each generation assumption |
| `haldane_within_14_15_16.pdf` / `.png` | Output: the figure shown below |

## Method

- **Haldane:** for each within-season interval, h = (mean<sub>2</sub> − mean<sub>1</sub>) / (pooled SD × number of generations).
- **Generations:** counted only during the breeding season (1 May – 31 December, 245 days), assuming 14, 15 or 16 generations per year.
- **Intervals used:** pairs of collections spanning a winter are excluded, because the number of generations over winter is unknown.

## Tests

1. **Rapid change:** are changes in CT<sub>min</sub> between consecutive collections larger than sampling error? Each interval is tested with Welch's t-test (from means, SDs and sample sizes), and the P-values are combined with Fisher's method. This test doesn't depend on generation time.
2. **Generation time:** does the assumed number of generations change the distribution of |haldanes|? Kruskal–Wallis test across the three assumptions.

## Requirements

R packages: `tidyverse`, `magrittr`, `data.table`, `lubridate` and `ggbeeswarm`. Run the script from this folder, so that it finds `Mean_CT_SD_CT_haldane.txt`.
