#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=hisat2-align
#SBATCH --array=1-24            # one task per sample (lines in LineBasesSingle.txt)
#SBATCH -e errors_%x_%A_%a.err
#SBATCH -o out_%x_%A_%a.out

### Map trimmed reads to the genome; output is a coordinate-sorted, indexed BAM

module load gcc/13.3.0-xp3epyt
module load hisat2
module load samtools

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
linelist=$BASE/Data/LineBasesSingle.txt   # one sample base name per line
#### ---------------------

TRIM_DIR=$BASE/Data/02_trimmed
INDEX=$BASE/SWD_Genome/hisat2_index/hisat2_index
OUT_DIR=$BASE/Data/04_alignments
mkdir -p $OUT_DIR

BaseName=$(cat $linelist | awk '{print $1}' | sed "${SLURM_ARRAY_TASK_ID}q;d"  )
echo "Aligning $BaseName"

R1=${TRIM_DIR}/${BaseName}_1_paired.fq.gz
R2=${TRIM_DIR}/${BaseName}_2_paired.fq.gz

hisat2 \
    -p 4 \
    -x $INDEX \
    -1 $R1 \
    -2 $R2 \
    | samtools sort -@ 4 -T $OUT_DIR/${BaseName}.tmp -o $OUT_DIR/${BaseName}.bam

samtools index $OUT_DIR/${BaseName}.bam
echo "Alignment complete"
