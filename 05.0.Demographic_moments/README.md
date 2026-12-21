# Demographic inference between Kentucky and Virginia (moments)

These scripts estimate the demographic history connecting Kentucky and Virginia *D. suzukii* populations: whether the two diverged with or without gene flow, when they split, their effective sizes and their migration rates. Four models are fit to two-population folded site frequency spectra (SFS) with [moments](https://momentsld.github.io/moments/), and then compared using AIC.

Each Kentucky sample is analyzed against each Virginia sample: 17 KY samples × 4 VA samples (`US-Vir17-VA1`, `US-Vir17-VA2`, `US-Vir18-VA3`, `US-Vir18-VA4`) = **68 pairs**, listed in `VA_KY_pairs.txt`. KY11, KY17 and KY20 are excluded. In every pair, pop1 is the KY sample and pop2 is the VA sample.

## Files

| Script | What it does | Input | Output |
|:--|:--|:--|:--|
| `VA_KY_pairs.txt` | The 68 KY–VA sample pairs, with columns `pop1` (KY) and `pop2` (VA) | — | — |
| `1.1.LaunchGenomaDuos.sh` | SLURM array (tasks 1–68) that runs `1.Genomalicious.SWD.R` once per pair | `VA_KY_pairs.txt` | — |
| `1.Genomalicious.SWD.R` | For one pair: subsets the Pool-Seq data (coverage 10–150× per pool, MAF ≥ 0.01), converts read counts to allele frequencies, and computes each pool's effective sample size from the number of flies and the mean depth. Then uses [genomalicious](https://github.com/j-a-thia/genomalicious) to write a dadi-format SNP file. | `auto.pooldata.new.rds`, `swd.metadata.txt` | `dadi_objects_duos/probs.<KY>.<VA>.delim` (SNP data); `L_meta_objects_duos/probs.<KY>.<VA>.meta` (effective sample sizes and number of SNPs `L`) |
| `2.1.moments_onepop.py` | **Null model:** a single population with a bottleneck followed by growth, and no split (parameters nuB, nuF, T) | Files from Step 1 | `null/<pair>_output.null.txt` |
| `2.2.moments_split_mig.py` | **Split with symmetric migration** (parameters nu1, nu2, T, m) | Files from Step 1 | `split_mig/<pair>_output.migsym.txt` |
| `2.3.moments_split_migasym.py` | **Split with asymmetric migration** (parameters nu1, nu2, T, m12, m21) | Files from Step 1 | `split_migasym/<pair>_output.migasymm.txt` |
| `2.4.moments_split_isolation.py` | **Split in strict isolation**, with no migration (parameters nu1, nu2, T) | Files from Step 1 | `split_nomig/<pair>_output.nomig.txt` |
| `3.Moments_Launcher.sh` | SLURM array (tasks 0–67) that runs any one of the `2.x` model scripts for every pair | A `2.x` script, given as the argument | — |
| `4.collect_results_AIC.R` | Gathers the results from all four models, keeps the best-scoring (lowest-AIC) run for each pair and model, and compares the models by AIC. For the symmetric-migration model, it converts parameters into effective sizes (KY and VA), divergence time in years, and migrants per generation in each direction, using a genome length of 2.823 × 10⁸ bp and μ = 2.8 × 10⁻⁹. | The four model output folders | `AICplots.pdf`, plus summary tables printed to the console |

Each model script folds the SFS (the reference allele isn't necessarily ancestral) and projects it to the pools' effective sample sizes. It then runs 100 optimizations from random starting values and writes one line per run, giving the parameter estimates, θ, the log-likelihood and the AIC.

## Run order

```
sbatch 1.1.LaunchGenomaDuos.sh                          # build the SFS input files for the 68 pairs
sbatch 3.Moments_Launcher.sh 2.1.moments_onepop.py        # fit each model
sbatch 3.Moments_Launcher.sh 2.2.moments_split_mig.py
sbatch 3.Moments_Launcher.sh 2.3.moments_split_migasym.py
sbatch 3.Moments_Launcher.sh 2.4.moments_split_isolation.py
Rscript 4.collect_results_AIC.R                           # compare models and summarize estimates
```

All scripts expect to be run from this folder, where `VA_KY_pairs.txt` is.

## Constants

- Mutation rate μ = 2.8 × 10⁻⁹ per site per generation (Keightley *et al.* 2014)
- 15 generations per year in the Python scripts; Script 4 uses 16

## Requirements

- SLURM
- R with `genomalicious`, `poolfstat`, `SeqArray`, `data.table`, `dplyr`, `magrittr`, `tidyverse`, `foreach`, `reshape2` and `gmodels`
- Python with `moments`, `dadi`, `numpy` and `pandas`, in a conda environment named `moments`

Input paths are hard-coded in `1.Genomalicious.SWD.R`. Edit them to match your system.
