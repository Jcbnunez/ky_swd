#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=Trimmomatic
#SBATCH --array=1-48            # must equal the number of lines in LineBases.txt
#SBATCH -e errors_%x_%A_%a.err
#SBATCH -o out_%x_%A_%a.out

### Adapter/quality trimming of paired-end reads

module load gcc/13.3.0-xp3epyt
module load trimmomatic

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
RAW_DIR=/netfiles/nunezlab/D_suzukii_resources/Datasets/Cold_Tolerance_NickTeets/RawData
linelist=$BASE/Data/LineBases.txt      # sample base names (<base>_1.fq.gz / <base>_2.fq.gz)
#### ---------------------

TRIM_DIR=$BASE/Data/02_trimmed
mkdir -p $TRIM_DIR

BaseName=$(cat $linelist | awk '{print $1}' | sed "${SLURM_ARRAY_TASK_ID}q;d"  )
echo $BaseName

R1=${RAW_DIR}/${BaseName}_1.fq.gz
R2=${RAW_DIR}/${BaseName}_2.fq.gz

trimmomatic PE -threads 4 \
    $R1 \
    $R2 \
    $TRIM_DIR/${BaseName}_1_paired.fq.gz \
    $TRIM_DIR/${BaseName}_1_unpaired.fq.gz \
    $TRIM_DIR/${BaseName}_2_paired.fq.gz \
    $TRIM_DIR/${BaseName}_2_unpaired.fq.gz \
    LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
