# Rate of phenotypic change in cold tolerance (haldanes)

This analysis measures how fast mean cold tolerance (CT<sub>min</sub>) changes between consecutive collections at each Kentucky site, in haldanes (standard deviations per generation). It then compares the rate of change within a growing season with the rate across winters.

## Files

| File | Description |
|:--|:--|
| `Mean_CT_SD_CT_haldane.txt` | CT<sub>min</sub> summary for each sequenced pool: site (`Locality`: Berea or Lexington), mean and SD of CT<sub>min</sub>, pool ID (`Sequenced_pool`, e.g. KY4), collection date (m/d/yy) and number of flies phenotyped (`N`) |
| `1.Run_haldane_analysis.R` | Sorts each site's samples by date and computes a haldane for every pair of consecutive samples: the difference in mean CT<sub>min</sub> divided by the pooled SD and by the number of generations between them. Each pair is labeled within a growing season (same year) or across growing seasons (different years). Prints the mean absolute haldane for each type and plots them. |
| `haldane_15_vs_16.py` | Sensitivity check: repeats the calculation with 15 and with 16 generations per year and plots both side by side (`haldane_15_vs_16.png`/`.pdf`, with values in `haldanes_15_vs_16.txt`) |

## Generation time

Generations are counted only during the breeding season, from 1 May to 31 December (245 days), at **16 generations per year**. No generations are counted over winter, so a pair of samples spanning a winter gets credit only for the breeding-season days between them.

## Output

- `haldane_plot.pdf`: absolute haldanes for within- and across-season pairs (box plots with points)
- Mean absolute haldane for each type, printed to the console

## Sensitivity to the number of generations per year

Other analyses in this project assume 15 generations per year rather than 16. `haldane_15_vs_16.py` repeats the same calculation with both values.

![Haldanes with 15 vs 16 generations per year](haldane_15_vs_16.png)

| | 15 gen/yr | 16 gen/yr |
|:--|:--:|:--:|
| Within a growing season (n = 11), mean \|haldane\| | 0.242 | 0.226 |
| Across growing seasons (n = 6), mean \|haldane\| | 0.051 | 0.047 |

**The results are unaffected by this choice.** The number of generations only rescales every haldane by the same factor (16/15 ≈ 1.067). The ordering of pairs, the shape of the distributions and the ratio between the two groups stay the same: within-season change is about 4.8× faster than across-season change either way. Rank-based tests also give the same result. Only the absolute values differ slightly.

## Requirements

- **Main analysis:** R packages `tidyverse`, `magrittr`, `data.table`, `lubridate` and `ggbeeswarm`.
- **Sensitivity check:** Python with `pandas`, `numpy` and `matplotlib`.

Run the scripts from this folder, so that they find `Mean_CT_SD_CT_haldane.txt`.
