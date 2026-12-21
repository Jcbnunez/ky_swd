#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --job-name=hisat2-build
#SBATCH -e errors_%x_%j.err
#SBATCH -o out_%x_%j.out

### Build the HISAT2 index of the D. suzukii IsoJap1 assembly (run once)

module load gcc/13.3.0-xp3epyt
module load hisat2

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
GENOME=/netfiles/nunezlab/D_suzukii_resources/genomes/MG_INRA2024_genome/dsu_isojap1_chrlevel_ncbi.fa
#### ---------------------

INDEX_DIR=$BASE/SWD_Genome/hisat2_index
mkdir -p $INDEX_DIR

# index prefix: $INDEX_DIR/hisat2_index  (used by 05_run_hisat2.sh)
hisat2-build -p 4 -f $GENOME $INDEX_DIR/hisat2_index
