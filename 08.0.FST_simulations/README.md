# Simulations: sensitivity of F<sub>ST</sub> to the winter bottleneck

These forward simulations ask how strongly the winter population crash shapes genetic differentiation within and between years. Each run simulates a single *D. suzukii*-like population over 10 years of seasons: 11 summer generations at the optimal temperature followed by 4 winter generations at a colder temperature that reduces reproduction. Allele frequencies are recorded every generation, and pairwise F<sub>ST</sub> is then computed between generations. The aim is to see how seasonal and yearly F<sub>ST</sub> change as the winter gets harsher, which helps interpret the F<sub>ST</sub> observed in the Kentucky time series.

## Model

- **SLiM 4.3 (nonWF):** a single population with carrying capacity K = 2,100 and non-overlapping generations, started from neutral standing variation (an msprime VCF of a 100 kb region).
- **Selection:** none; all mutations are neutral. Temperature affects only population size, through mean fecundity, which follows a Norberg-type thermal performance curve with optimum Z = 0 and width w = 0.4.
- **Winter strength:** set by the winter temperature `wt`, from −0.1 (mild) to −0.9 (severe). Lower values mean lower winter fecundity and a bigger crash.
- **Runs:** 150 generations (10 years); 10 replicates per winter temperature.

## Files

| File | Description |
|:--|:--|
| `par.txt` | The nine winter temperatures simulated (`wt` = −0.1 to −0.9), each with the base name used for its output file (`AF.bwt10` to `AF.bwt90`) |
| `seasonalFST.sh` | SLURM array (tasks 1–9, one per winter temperature) that runs 10 SLiM replicates for each value in `par.txt` |
| `8.12.25_AF_FST.slim` | The SLiM model. Each generation, it appends to `<basename>.txt` one row per segregating mutation: replicate, generation, position, mutation ID, frequency, winter temperature, season, year, generation within summer, generation within winter, and population size. |
| `plots_coarse.R` | Reads the simulation output (winter temperatures −0.1 to −0.8) and plots population size through time and the harmonic-mean population size by season and winter temperature. Within each replicate it treats every generation as a "pool" and computes pairwise F<sub>ST</sub> between generations (poolfstat, ANOVA method; 1,000× artificial coverage; pool size = population size). It then summarizes F<sub>ST</sub> between seasons within a year and between years. |

## Run order

```
sbatch seasonalFST.sh      # 9 winter temperatures x 10 replicates -> AF.bwt*.txt
Rscript plots_coarse.R     # population size and FST summaries
```

## Outputs (`plots_coarse.R`)

- `coarse_demographic_N.pdf`: mean population size through time for each winter temperature
- `coarse_seasonal_drops.pdf`, `coarse_seasonal_drops_delta.pdf`: harmonic-mean population size by season and by replicate
- `coarse_boxplots_all.pdf`: median F<sub>ST</sub> for within-year (season-to-season) and between-year comparisons, by winter temperature

## Requirements

- SLiM 4.3 and SLURM
- The neutral starting VCF (`Neutral_L100K_N500K.vcf`)
- R packages: `poolfstat`, `data.table`, `tidyverse`, `magrittr`, `foreach` and `psych`

Paths are hard-coded in `seasonalFST.sh`, the SLiM script (VCF path) and `plots_coarse.R`. Edit them to match your system.
