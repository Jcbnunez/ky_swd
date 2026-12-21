# Weather and thermal tolerance (CT<sub>min</sub>) regressions

These R scripts test whether the cold tolerance (CT<sub>min</sub>) of Kentucky *D. suzukii* is related to the weather the flies experienced before collection. Hourly weather for Lexington and Berea comes from [NASA POWER](https://power.larc.nasa.gov/) via the `nasapower` package. Each weather variable is summarized over several windows before each collection date. The summaries are then regressed against CT<sub>min</sub> in the field-caught (Parental) and lab-reared F4 generations, and compared against a permutation null.

## Files

| Script | What it does | Main inputs | Outputs |
|:--|:--|:--|:--|
| `1.KYWeatherScript.R` | Downloads hourly NASA POWER weather for Lexington and Berea, from each city's earliest sample to August 2024: temperature at 2 m (`T2M`), relative humidity (`RH2M`) and precipitation (`PRECTOTCORR`) | Sample metadata (city, coordinates, collection date) | `KYWeatherData.mgarvin.csv` |
| `2.MGWeatherManipulation.R` | Downloads hourly weather for both cities (2015–2024). For each phenotyped sample, it summarizes each variable over 11 windows before collection (0–7, 0–15, 0–30, 7–15, 15–30, 30–60, 60–90, 15–45, 45–75, 0–60 and 0–90 days) using six statistics: mean, minimum, maximum, variance, the proportion of days with a maximum above 32 °C (`prop. max`), and the proportion of days with a minimum below 5 °C (`prop. min`). The last two are computed for T2M only. | `Means_CT_min_FINAL.csv` (CT<sub>min</sub> phenotypes) | `SlicedWeatherData.JCBN_MOG.Jun5_2025.Rdata` |
| `2.extra.sliceforgenomicKY.R` | *Optional.* Defines the same windows and statistics for the Kentucky Pool-Seq (genomic) samples, using the weather from Script 1 | `KYWeatherData...csv`, sample metadata | — |
| `3.explore_weather_slices.R` | Quick look at the sliced weather data, e.g. mean temperature in each window for one sample | Sliced weather table | Exploratory plot (not saved) |
| `4.WeatherFigureCreation.R` | For every combination of generation, statistic, variable and window, compares two mixed models with a likelihood-ratio test: `ctmin ~ value + (1 \| site_year) + (1 \| Fruit type)` against the same model without `value`. The test is repeated 100 times with CT<sub>min</sub> shuffled across samples to build a null distribution. Keeps the combinations whose observed p-value falls below the 5th percentile of the permutations in both generations. | Sliced weather `.Rdata`, `Means_CT_min_FINAL.csv` | `GLM_models_output_JCBN_Jun6.Rdata` (observed and permuted LRT p-values) |
| `5.plot_regressions.R` | Mixed models of CT<sub>min</sub> on collection date (Julian day) in each generation. Plots for the leading weather variable, the proportion of days above 32 °C in the 7 days before collection: observed vs permuted p-values, and CT<sub>min</sub> against that proportion, with mixed models for each generation. | Sliced weather `.Rdata`, model output from Script 4, `Means_CT_min_FINAL.csv` | `p1.pdf`, `propplot.pdf` |

## Run order

```
Rscript 1.KYWeatherScript.R            # weather download (Script 2 also downloads its own copy)
Rscript 2.MGWeatherManipulation.R      # weather summaries per sample and window
Rscript 2.extra.sliceforgenomicKY.R    # optional: same for the genomic samples
Rscript 3.explore_weather_slices.R     # optional: exploration
Rscript 4.WeatherFigureCreation.R      # mixed models and permutations (slow)
Rscript 5.plot_regressions.R           # figures
```

## Requirements

R packages: `nasapower`, `tidyverse`, `data.table`, `magrittr`, `foreach`, `lubridate`, `reshape2`, `lme4` and `lmerTest`. Downloading weather needs an internet connection.

Input and output paths are hard-coded in each script. Edit them to match your system.
