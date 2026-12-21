#!/bin/bash
### Quick look at the featureCounts assignment summary

#### --- user settings ---
BASE=/gpfs2/scratch/cforman1/Projects/SWD_Thermal
#### ---------------------

COUNT_DIR=$BASE/Data/07_counts

column -t $COUNT_DIR/gene_counts.txt.summary | head -20 > $COUNT_DIR/gene_counts_summary.txt
cat $COUNT_DIR/gene_counts_summary.txt
