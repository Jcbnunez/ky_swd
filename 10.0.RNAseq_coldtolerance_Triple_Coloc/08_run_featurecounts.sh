#!/bin/bash
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=6G
#SBATCH --time=48:00:00
#SBATCH --job-name=featurecounts
#SBATCH -e errors_%x_%j.err
#SBATCH -o out_%x_%j.out

### Count read pairs per gene for all samples (single job -> one count table)

module load subread

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
GTF=/netfiles/nunezlab/D_suzukii_resources/Annotations_and_GO/version_MG_INRA2024_genome/gtf_gowind.swd.gtf
STRAND=0     # 0 = unstranded, 1 = stranded, 2 = reversely stranded (match the library prep)
#### ---------------------

BAM_DIR=$BASE/Data/04_alignments
OUT_DIR=$BASE/Data/07_counts
mkdir -p $OUT_DIR

# -p: paired-end. With Subread >= 2.0.2 also add --countReadPairs to count fragments.
featureCounts \
    -T 4 \
    -p \
    -s $STRAND \
    -a $GTF \
    -o $OUT_DIR/gene_counts.txt \
    $BAM_DIR/*.bam
