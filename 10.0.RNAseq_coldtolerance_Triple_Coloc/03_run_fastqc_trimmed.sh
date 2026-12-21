#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=TrimQC
#SBATCH -e errors_%x_%j.err
#SBATCH -o out_%x_%j.out

### Quality control of the trimmed reads (single job: runs on all trimmed files)

module load gcc/13.3.0-xp3epyt
module load fastqc

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
#### ---------------------

TRIM_DIR=$BASE/Data/02_trimmed
OUT_DIR=$BASE/Data/03_fastqc_trimmed
mkdir -p $OUT_DIR

fastqc -t 4 \
    $TRIM_DIR/*_paired.fq.gz \
    --outdir $OUT_DIR

echo "FastQC trimmed complete"
