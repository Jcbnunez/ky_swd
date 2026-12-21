### Tables of differential expression results (full and significant genes)
### Row names / gene.name are NCBI GeneIDs; gene symbols added from dsuz_genes.txt.
library(DESeq2)
library(tidyverse)
library(magrittr)

#### --- user settings ---
BASE <- "/gpfs2/scratch/cforman1/Projects/SWD_Thermal"
gene_names_file <- file.path(BASE, "Scripts/dsuz_genes.txt")   # gene symbol <tab> NCBI GeneID
#### ---------------------

dds <- readRDS(file.path(BASE, "Data/ExpressionTable/ExpressionTable.rds"))

gene_names <- read.table(gene_names_file, sep = "\t", col.names = c("symbol", "GeneID"),
                         colClasses = "character", quote = "")

res_table <- function(line){
  results(dds, contrast = c("condition", paste0(line, "_E"), paste0(line, "_C"))) %>%
    as.data.frame() %>%
    mutate(gene.name = rownames(.)) %>%
    mutate(gene.symbol = gene_names$symbol[match(gene.name, gene_names$GeneID)])
}

# LX28 tables (used in the paper; LX28_full.Rdata is read by COLOCALIZE_plus_AdaptTrack.R)
res_LX28 <- res_table("LX28")

res_LX28 %>%
  select(gene.name, gene.symbol, padj) %>%
  filter(padj <= 0.01) ->
  signif_in_LX28

save(signif_in_LX28, file = file.path(BASE, "signif_in_LX28.Rdata"))
save(res_LX28, file = file.path(BASE, "LX28_full.Rdata"))

# LX13 tables (not used in the paper)
res_LX13 <- res_table("LX13")

res_LX13 %>%
  select(gene.name, gene.symbol, padj) %>%
  filter(padj <= 0.01) ->
  signif_in_LX13

save(signif_in_LX13, file = file.path(BASE, "signif_in_LX13.Rdata"))
save(res_LX13, file = file.path(BASE, "LX13_full.Rdata"))
