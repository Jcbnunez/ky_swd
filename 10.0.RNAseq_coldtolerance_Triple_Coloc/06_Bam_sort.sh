#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=BAMsort
#SBATCH --array=1-24            # one task per sample (lines in LineBasesSingle.txt)
#SBATCH -e errors_%x_%A_%a.err
#SBATCH -o out_%x_%A_%a.out

### OPTIONAL: 05_run_hisat2.sh already writes sorted + indexed BAMs.
### This step re-sorts them into a separate folder used by 07_Qualimap.sh.
### (Kept separate so featureCounts does not count the same sample twice.)

module load gcc/13.3.0-xp3epyt
module load samtools

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
linelist=$BASE/Data/LineBasesSingle.txt
#### ---------------------

NTHREADS=$SLURM_CPUS_ON_NODE
SAMTOOLS_THREADS=$(($NTHREADS-1))

IN_DIR=$BASE/Data/04_alignments
OUT_DIR=$BASE/Data/05_BAM_sorted
mkdir -p $OUT_DIR

BaseName=$( cat $linelist |  awk '{print $1}' | sed "${SLURM_ARRAY_TASK_ID}q;d" )

samtools sort -T $OUT_DIR/${BaseName}.tmp --threads $SAMTOOLS_THREADS \
    $IN_DIR/${BaseName}.bam > $OUT_DIR/${BaseName}.sorted.bam

samtools index -@ $SAMTOOLS_THREADS \
    $OUT_DIR/${BaseName}.sorted.bam
