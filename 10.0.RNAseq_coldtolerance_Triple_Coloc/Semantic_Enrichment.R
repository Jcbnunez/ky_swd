### Semantic similarity of GO terms (rrvgo) annotated to LX28 DEGs (padj < 0.01),
### for all DEGs and for DEGs in the C2 (seasonal) gene set.
### Note: this summarizes the GO terms ANNOTATED to the DEGs, not topGO-enriched terms.
library(data.table)
library(tidyverse)
library(rrvgo)
library(org.Dm.eg.db)
library(DESeq2)

#### --- user settings ---
BASE <- "/gpfs2/scratch/cforman1/Projects/SWD_Thermal"
go_file <- "/netfiles/nunezlab/D_suzukii_resources/Annotations_and_GO/version_MG_INRA2024_genome/parsed_go_named.SWD.funcassione.txt"
c2_file <- "/gpfs2/scratch/jcnunez/Dsu.prelim.data/RNA_seq_exploration/lx28.diff.annot.Rdata"  # genes with category == "C2"
padj_cut <- 0.01
#### ---------------------

plot_dir <- file.path(BASE, "Plots")
data_dir <- file.path(BASE, "Data")
dir.create(plot_dir, showWarnings = FALSE)

# Differential expression results, LX28 experimental vs control
ddsSWD <- readRDS(file.path(data_dir, "ExpressionTable/ExpressionTable.rds"))
res_LX28 <- results(ddsSWD, contrast = c("condition", "LX28_E", "LX28_C"))

res_LX28_df <- as.data.frame(res_LX28)
res_LX28_df$geneID <- gsub("LOC", "", rownames(res_LX28_df))   # NCBI GeneIDs

# GO annotation -> one row per gene x GO term
gofile <- fread(go_file, header = FALSE, sep = "\t", quote = "")
dsuz_go <- gofile %>%
  dplyr::select(GO = V1, geneID = V3) %>%
  separate_rows(geneID, sep = " ") %>%
  filter(!is.na(geneID), geneID != "", !is.na(GO), GO != "") %>%
  distinct()

# GO terms of a set of DEGs, each scored by the best -log10(padj) among its genes
go_scores <- function(deg_df){
  deg_df %>%
    inner_join(dsuz_go, by = "geneID") %>%
    group_by(GO) %>%
    summarise(score = max(-log10(padj)), .groups = "drop")
}

semantic_summary <- function(scores_df, tag, title){
  simMatrix <- calculateSimMatrix(
    scores_df$GO,
    orgdb = "org.Dm.eg.db", # D. melanogaster GO structure
    ont = "BP",
    method = "Rel"
  )
  save(simMatrix, file = file.path(data_dir, paste0("GO_sem.sim_", tag, ".simmatrix.Rdata")))

  reducedTerms <- reduceSimMatrix(
    simMatrix,
    scores = setNames(scores_df$score, scores_df$GO),
    threshold = 0.7,
    orgdb = "org.Dm.eg.db"
  )
  save(reducedTerms, file = file.path(data_dir, paste0("GO_sem.sim_", tag, ".reducedTerms.Rdata")))

  pdf(file.path(plot_dir, paste0(tag, "_heatmap.pdf")), width = 10, height = 8)
  heatmapPlot(simMatrix,
              reducedTerms,
              annotateParent = TRUE,
              annotationLabel = "parentTerm",
              fontsize = 6,
              main = title)
  dev.off()

  invisible(reducedTerms)
}

#### All LX28 DEGs
res_LX28_df %>%
  filter(!is.na(padj), padj < padj_cut) ->
  LX28_deg

semantic_summary(go_scores(LX28_deg), "LX28",
                 "Semantic Similarity for LX28 GO Terms")

#### LX28 DEGs in the C2 gene set
lx28diffdata <- get(load(c2_file))
lx28diffdata %>% filter(category == "C2") %>% .$gene.name -> C2_genes

LX28_deg %>%
  filter(geneID %in% C2_genes) ->
  LX28C2_deg

semantic_summary(go_scores(LX28C2_deg), "LX28C2",
                 "Semantic Similarity for LX28 GO Terms Enriched in C2")
