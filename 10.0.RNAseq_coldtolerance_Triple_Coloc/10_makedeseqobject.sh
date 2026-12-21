# Load modules
module load Rtidyverse
R

library(DESeq2)

# 1. Load the featureCounts text file

fc_output <- read.table("/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/counts/gene_counts.txt", header = TRUE, sep = "\t", skip = 1, row.names = 1)



##################################################################################################


# Renaming sample names from LOC# to gene names

# Your translation/reference data frame
ref_table <- read.table("/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Scripts/dsuz_genes.txt")

# Match the current row names against the reference table's mapping column

#matched_indices <- match(
#(rownames(fc_output)),
#make.unique(ref_table$V1))


#matched_indices <- match(ref_table$V1, ref_table$V2)

# Swap row names safely with corresponding matches
#rownames(fc_output) <- ref_table$V2[matched_indices]


#output <- merge(ref_table, fc_output, by = "V2")[,-1]
#rownames(output) <- 'ref_table$V2'


rownames(fc_output) <- ref_table[match(rownames(fc_output)), ref_table$V2]


DATA %>%
  inner_join(ref_table, by = "V1") %>%
  select(V1 = gene_id, sample1:sample3)


# Assign names to variables
LOCID <- ref_table$V2
geneid <- ref_table$V1

# Target list to update
count_ids <- rownames(fc_output)

# Pull matching IDs
newnames <- geneid[match(outlier_genes_BV6, LOCID)]

# Add column with corresponding GeneIDs
outlier_genes_BV6 <- mutate(outlier_genes_BV6, GeneID = newnames)

rownames(fc_output) <- make.unique(newnames[!is.na(newnames)])



##################################################################################################







# Extract only the sample count columns (Column 6 onwards, since GeneID is now row.names)
# Column 1-5 inside fc_output are now Chr, Start, End, Strand, Length
countData <- as.matrix(fc_output[, 6:ncol(fc_output)])

# Clean sample names (Optional: remove file paths/extensions from BAM headers)
colnames(countData) <- gsub("\\.bam$", "", colnames(countData)) 
colnames(countData) <- gsub("gpfs2.scratch.cforman1.Projects.SWD_Thermal.Data.alignments.", "", colnames(countData))
colnames(countData) <- gsub("X.", "", colnames(countData)) 


# 2. Preparing the Sample Metadata (colData)DESeq2 requires a standalone metadata data frame where the row names exactly match the column names of your count matrix. Define experimental factors manually
sample_names <- colnames(countData)


condition_factors <- c(rep("BV6_C", times=3), rep("BV6_E", times=3), rep("FC55_C", times=3), rep("FC55_E", times=3), rep("LX13_C", times=3), rep("LX13_E", times=3), rep("LX28_C", times=3), rep("LX28_E", times=3)) # Adjust to your setup

colData <- data.frame(
  row.names = sample_names,
  condition = as.factor(condition_factors)
)

# Crucial check: Ensure the sample names align perfectly
all(rownames(colData) == colnames(countData)) # Must return TRUE


# Creating the DESeq2 Object Ensure your reference/control group is set as the baseline level before constructing the object. Set reference level (e.g., Control group serves as the baseline)
colData$condition <- relevel(colData$condition, ref = "BV6_C")


# 3. Build the DESeqDataSet object
dds <- DESeqDataSetFromMatrix(
  countData = countData,
  colData = colData,
  design = ~ condition
)
# 4. Running the Differential Expression Analysis: low-count filtering and the standard DESeq2 statistical pipeline. Pre-filter low count genes to save memory (keep genes with >= 10 reads in at least 3 samples)
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep,]

# Execute differential expression pipeline
dds <- DESeq(dds)

# Compare corresponding control and experimental groups
res_BV6 <- results(dds, contrast = c("condition", "BV6_E", "BV6_C"))
res_FC55 <- results(dds, contrast = c("condition", "FC55_E", "FC55_C"))
res_LX13 <- results(dds, contrast = c("condition", "LX13_E", "LX13_C"))
res_LX28 <- results(dds, contrast = c("condition", "LX28_E", "LX28_C"))

# View summaries
summary(res_BV6)
summary(res_FC55)
summary(res_LX13)
summary(res_LX28)


# Save as RDS object
> saveRDS(dds, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/ExpressionTable/ExpressionTable.rds")





