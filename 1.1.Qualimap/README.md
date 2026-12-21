# Mapping quality control (KY Pool-Seq samples)

This folder runs Qualimap on the final BAM file of each of the 20 Kentucky *D. suzukii* Pool-Seq samples. The reports show coverage depth, mapping quality, insert sizes and other mapping statistics, so you can check each sample's mapping before SNP calling.

## Files

| Script | What it does | Input | Output |
|:--|:--|:--|:--|
| `1.1.1.run_qualimap.sh` | Runs `qualimap bamqc` on one sample's deduplicated BAM file | `bam_files_final/KY<n>.dedup.bam` (from the mapping step) | `all_KY_quals/KY<n>_qual/`, containing an HTML report, plots and `genome_results.txt` |

## Usage

```
sbatch 1.1.1.run_qualimap.sh
```

Each SLURM array task handles one sample, and the task ID is the sample number: task 5 runs on `KY5.dedup.bam`. Unlike the other steps, this script doesn't read the sample IDs from `SampleId_metadata.txt`.

## Requirements

- SLURM (written for the UVM VACC `bluemoon` partition)
- [Qualimap v2.2.1](http://qualimap.conesalab.org/), which needs Java

Paths to software and data are hard-coded at the top of the script. Edit them to match your system.
