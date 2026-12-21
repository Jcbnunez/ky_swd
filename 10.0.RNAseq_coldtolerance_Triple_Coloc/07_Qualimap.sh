#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=qualimap
#SBATCH --array=1-24            # one task per sample (lines in LineBasesSingle.txt)
#SBATCH -e errors_%x_%A_%a.err
#SBATCH -o out_%x_%A_%a.out

### Mapping quality control (Qualimap bamqc) for each sample

module load gcc/13.3.0-xp3epyt
module load qualimap

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
linelist=$BASE/Data/LineBasesSingle.txt
#### ---------------------

MEM_NODE=$(($(($SLURM_MEM_PER_NODE/1024))-1))   # leave ~1 GB headroom

IN_DIR=$BASE/Data/05_BAM_sorted
OUT_DIR=$BASE/Data/06_BAM_QC
mkdir -p $OUT_DIR

BaseName=$( cat $linelist |  awk '{print $1}' | sed "${SLURM_ARRAY_TASK_ID}q;d" )

qualimap bamqc \
    -bam $IN_DIR/${BaseName}.sorted.bam \
    -nt 4 \
    --java-mem-size=${MEM_NODE}G \
    -outdir $OUT_DIR/${BaseName}_QC

echo "done"
