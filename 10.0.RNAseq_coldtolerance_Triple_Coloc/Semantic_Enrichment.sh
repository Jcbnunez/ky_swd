library(data.table)
library(ggplot2)
library(patchwork)
library(foreach)
library(doMC)
registerDoMC(10)
library(tidyr)
library(dplyr)
library(ggpubr)
library(rrvgo)
library(org.Dm.eg.db)
library(gridExtra)
library(grid)
library(DESeq2)

# Load differential expression table
ddsSWD <- readRDS(file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/ExpressionTable/ExpressionTable.rds")

# Load results from differential expression table
res_LX28 <- results(ddsSWD, contrast = c("condition", "LX28_E", "LX28_C"))

# Load suzukii GO annotation table
gofile <- fread("/netfiles/nunezlab/D_suzukii_resources/Annotations_and_GO/version_MG_INRA2024_genome/parsed_go_named.SWD.funcassione.txt")

# Filter for significance
LX28signif <- res_LX28 %>% as.data.frame %>% filter(padj < 0.01)


# Filter FOR log2FoldChange < or > 0


# Row names are formatted LOC_ENTREZID#
# Need to convert to just ENTREZID, which is just #
rownames(LX28signif) <- gsub("LOC", "", rownames(LX28signif))
rownames(res_LX28) <- gsub("LOC", "", rownames(res_LX28))


# Making term2gene file

term2genefile <- gofile %>% 
  dplyr::select(V3, V1)


# Convert results to data frame
res_LX28_df <- as.data.frame(res_LX28)

# Add geneID column from rownames
res_LX28_df$geneID <- rownames(res_LX28_df)
res_LX28_df <- res_LX28_df[, c("geneID", setdiff(names(res_LX28_df), "geneID"))]

#res_LX28_df %>%
#filter(geneID %in% C2_genes) -> Lx28c2

# Read GO terms file (dsuz_go) provided in 
dsuz_go <- term2genefile %>%
  na.omit()  # remove missing GO annotations
  
  dsuz_go <- dsuz_go %>% 
  dplyr::rename(
    GO = V1,
    geneID = V3
  )

# Identify DEGs that have GO annotations
#res_LX28_GO <- Lx28c2[Lx28c2$geneID %in% dsuz_go$geneID, ]
res_LX28_GO <- res_LX28_df[res_LX28_df$geneID %in% dsuz_go$geneID, ]



# Keep only significant DEGs 
res_LX28_GO_sig <- subset(res_LX28_GO, padj < 0.01)


# Merge with GO annotations
dsuz_stat <- merge(res_LX28_GO_sig, dsuz_go, by = "geneID")



###################################################################################################

# FOR ONLY GENES ENRICHED IN LX28

simMatrix <- calculateSimMatrix(
  dsuz_stat$GO,
  orgdb = "org.Dm.eg.db", # <- for Drosophila
  ont = "BP",               # Biologiocal Process (BP), Molecular Function (MF) or Cellular Compartment (CC)
  method = "Rel"            # One of "Resnik", "Lin", "Rel", "Jiang" and "Wang" methods.
)

save(simMatrix, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/GO_sem.sim_LX28.simmatrix.Rdata" )

reducedTerms <- reduceSimMatrix(
  simMatrix,
  scores = setNames(-log10(dsuz_stat$padj), dsuz_stat$GO),
  threshold = 0.7,
  orgdb = "org.Dm.eg.db"
)

save(reducedTerms, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/GO_sem.sim_LX28.reducedTerms.Rdata")


# Visualize

LX28_heatmap <- heatmapPlot(simMatrix,
            reducedTerms,
            annotateParent = TRUE,
            annotationLabel = "parentTerm",
            fontsize = 6,
            main = "Semantic Similarity for LX28 GO Terms")

ggsave(LX28_heatmap, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Plots/LX28_heatmap.pdf", width = 10)



####################################################################################################

# FOR GENES ENRICHED IN C2 AND LX28


# Load differential expression table
ddsSWD <- readRDS(file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/ExpressionTable/ExpressionTable.rds")

# Load results from differential expression table
res_LX28 <- results(ddsSWD, contrast = c("condition", "LX28_E", "LX28_C"))

# Load suzukii GO annotation table
gofile <- fread("/netfiles/nunezlab/D_suzukii_resources/Annotations_and_GO/version_MG_INRA2024_genome/parsed_go_named.SWD.funcassione.txt")

# Filter for significance
LX28signif <- res_LX28 %>% as.data.frame %>% filter(padj < 0.01)


# Filter FOR log2FoldChange < or > 0


# Row names are formatted LOC_ENTREZID#
# Need to convert to just ENTREZID, which is just #
rownames(LX28signif) <- gsub("LOC", "", rownames(LX28signif))
rownames(res_LX28) <- gsub("LOC", "", rownames(res_LX28))


# Making term2gene file

term2genefile <- gofile %>% 
  dplyr::select(V3, V1)


# Convert results to data frame
res_LX28_df <- as.data.frame(res_LX28)

# Add geneID column from rownames
res_LX28_df$geneID <- rownames(res_LX28_df)
res_LX28_df <- res_LX28_df[, c("geneID", setdiff(names(res_LX28_df), "geneID"))]

# For C2 gene comparison
lx28diffdata <- get(load("/gpfs2/scratch/jcnunez/Dsu.prelim.data/RNA_seq_exploration/lx28.diff.annot.Rdata"))

lx28diffdata %>% filter(category == "C2") %>% .$gene.name -> C2_genes

res_LX28_df %>%
filter(geneID %in% C2_genes) -> Lx28c2

# Read GO terms file (dsuz_go) provided in 
dsuz_go <- term2genefile %>%
  na.omit()  # remove missing GO annotations
  
  dsuz_go <- dsuz_go %>% 
  dplyr::rename(
    GO = V1,
    geneID = V3
  )

# Identify DEGs also in C2 set that have GO annotations
res_LX28C2_GO <- Lx28c2[Lx28c2$geneID %in% dsuz_go$geneID, ]



# Keep only significant DEGs 
res_C2_GO_sig <- subset(res_LX28C2_GO, padj < 0.01)


# Merge with GO annotations
dsuz_C2stat <- merge(res_C2_GO_sig, dsuz_go, by = "geneID")

C2simMatrix <- calculateSimMatrix(
  dsuz_C2stat$GO,
  orgdb = "org.Dm.eg.db", # <- for Drosophila
  ont = "BP",               # Biologiocal Process (BP), Molecular Function (MF) or Cellular Compartment (CC)
  method = "Rel"            # One of "Resnik", "Lin", "Rel", "Jiang" and "Wang" methods.
)

save(C2simMatrix, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/GO_sem.sim_LX28C2.simmatrix.Rdata" )

C2reducedTerms <- reduceSimMatrix(
  C2simMatrix,
  scores = setNames(-log10(dsuz_C2stat$padj), dsuz_C2stat$GO),
  threshold = 0.7,
  orgdb = "org.Dm.eg.db"
)

save(C2reducedTerms, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/GO_sem.sim_LX28C2.reducedTerms.Rdata")


# Visualize

LX28_C2heatmap <- heatmapPlot(C2simMatrix,
            C2reducedTerms,
            annotateParent = TRUE,
            annotationLabel = "parentTerm",
            fontsize = 6,
            main = "Semantic Similarity for LX28 GO Terms Enriched in C2")

ggsave(LX28_C2heatmap, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Plots/LX28_C2heatmap.pdf", width = 10)






