#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=FastQC
#SBATCH --array=1-48            # one task per FASTQ file (lines in LineNames.txt)
#SBATCH -e errors_%x_%A_%a.err
#SBATCH -o out_%x_%A_%a.out

### Quality control of the raw reads

module load gcc/13.3.0-xp3epyt
module load fastqc

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
RAW_DIR=/netfiles/nunezlab/D_suzukii_resources/Datasets/Cold_Tolerance_NickTeets/RawData
filelist=$BASE/Data/LineNames.txt      # one raw FASTQ file name per line
#### ---------------------

OUT_DIR=$BASE/Data/01_fastqc_raw
mkdir -p $OUT_DIR

file=$(cat ${filelist} | awk '{print $1}' | sed "${SLURM_ARRAY_TASK_ID}q;d" )

fastqc -t 4 \
    ${RAW_DIR}/${file} \
    --outdir $OUT_DIR

echo "FastQC done for " $file >> $BASE/Data/fastqclog.txt
