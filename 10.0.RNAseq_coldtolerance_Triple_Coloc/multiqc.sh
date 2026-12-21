#!/bin/bash
### Aggregate QC reports with MultiQC (raw reads, trimmed reads, gene counts)

module load gcc/13.3.0-xp3epyt
module load py-multiqc/1.15-fmpaaj7

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
#### ---------------------

DATA=$BASE/Data

## Raw reads (after 01_run_fastqc.sh)
multiqc $DATA/01_fastqc_raw -o $DATA/MultiQC_Raw

## Trimmed reads (after 03_run_fastqc_trimmed.sh)
multiqc $DATA/03_fastqc_trimmed -o $DATA/MultiQC_Trimmed

## Gene counts (after 08_run_featurecounts.sh)
multiqc $DATA/07_counts -o $DATA/MultiQC_Counts

# Download the multiqc_report.html files to view them locally (e.g. with scp).
