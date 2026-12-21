### Differential expression with DESeq2
### Builds the DESeq2 object from the featureCounts table and tests
### experimental (E) vs control (C) within each line. LX28 is the line used in the paper.
# module load Rtidyverse ; Rscript 10_makedeseqobject.R

library(DESeq2)
library(tidyverse)
library(magrittr)

#### --- user settings ---
BASE <- "/gpfs2/scratch/cforman1/Projects/SWD_Thermal"
#### ---------------------

counts_file <- file.path(BASE, "Data/07_counts/gene_counts.txt")
out_dir <- file.path(BASE, "Data/ExpressionTable")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Load the featureCounts table (row names = NCBI GeneIDs)
fc_output <- read.table(counts_file, header = TRUE, sep = "\t", skip = 1,
                        row.names = 1, check.names = FALSE)

# Columns 1-5 are Chr, Start, End, Strand, Length; samples start at column 6
countData <- as.matrix(fc_output[, 6:ncol(fc_output)])

# Clean sample names: keep only the BAM file name without path or extension
colnames(countData) <- sub("\\.bam$", "", basename(colnames(countData)))

# 2. Sample metadata
# The conditions are assigned by column ORDER (alphabetical order of the BAM files).
# Check the printed table below before continuing!
sample_names <- colnames(countData)

condition_factors <- c(rep("BV6_C", times=3), rep("BV6_E", times=3),
                       rep("FC55_C", times=3), rep("FC55_E", times=3),
                       rep("LX13_C", times=3), rep("LX13_E", times=3),
                       rep("LX28_C", times=3), rep("LX28_E", times=3))

stopifnot(length(condition_factors) == length(sample_names))

colData <- data.frame(
  row.names = sample_names,
  condition = as.factor(condition_factors)
)

### CHECK: each sample name should match its condition
print(data.frame(sample = sample_names, condition = condition_factors))

colData$condition <- relevel(colData$condition, ref = "BV6_C")

# 3. Build the DESeqDataSet object
dds <- DESeqDataSetFromMatrix(
  countData = countData,
  colData = colData,
  design = ~ condition
)

# 4. Pre-filter low-count genes (>= 10 reads in at least 3 samples) and run DESeq2
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep,]

dds <- DESeq(dds)

# Experimental vs control within each line
res_BV6  <- results(dds, contrast = c("condition", "BV6_E", "BV6_C"))
res_FC55 <- results(dds, contrast = c("condition", "FC55_E", "FC55_C"))
res_LX13 <- results(dds, contrast = c("condition", "LX13_E", "LX13_C"))
res_LX28 <- results(dds, contrast = c("condition", "LX28_E", "LX28_C"))

summary(res_LX28)

# 5. Save the DESeq2 object (used by LX_signif.R, the GO and the plotting scripts)
saveRDS(dds, file = file.path(out_dir, "ExpressionTable.rds"))
