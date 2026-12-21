### GO enrichment (topGO) of up- and down-regulated genes in LX28 (padj < 0.01), separately
library(tidyverse)
library(DESeq2)
library(data.table)
library(topGO)
library(GO.db)

#### --- user settings ---
BASE <- "/gpfs2/scratch/cforman1/Projects/SWD_Thermal"
go_file <- "/netfiles/nunezlab/D_suzukii_resources/Annotations_and_GO/version_MG_INRA2024_genome/parsed_go_named.SWD.funcassione.txt"
padj_cut <- 0.01
#### ---------------------

plot_dir <- file.path(BASE, "Plots")
dir.create(plot_dir, showWarnings = FALSE)

# Differential expression results, LX28 experimental vs control
ddsSWD <- readRDS(file.path(BASE, "Data/ExpressionTable/ExpressionTable.rds"))
res_LX28 <- results(ddsSWD, contrast = c("condition", "LX28_E", "LX28_C"))

res_LX28_df <- as.data.frame(res_LX28)
res_LX28_df$geneID <- gsub("LOC", "", rownames(res_LX28_df))   # NCBI GeneIDs

# GO annotation: one row per GO term, genes space-separated in column 3
# -> one row per gene x GO term
gofile <- fread(go_file, header = FALSE, sep = "\t", quote = "")
dsuz_go <- gofile %>%
  dplyr::select(GO = V1, geneID = V3) %>%
  separate_rows(geneID, sep = " ") %>%
  filter(!is.na(geneID), geneID != "", !is.na(GO), GO != "") %>%
  distinct()

# Gene universe: genes tested by DESeq2 (non-NA padj) that have GO annotations
tested <- res_LX28_df %>% filter(!is.na(padj))
universe <- intersect(tested$geneID, dsuz_go$geneID)

gene2GO <- dsuz_go %>%
  filter(geneID %in% universe) %>%
  group_by(geneID) %>%
  summarise(GO = list(unique(GO)), .groups = "drop") %>%
  with(setNames(GO, geneID))

# Up- and down-regulated DEGs
deg_up   <- tested %>% filter(padj < padj_cut, log2FoldChange > 0) %>% .$geneID
deg_down <- tested %>% filter(padj < padj_cut, log2FoldChange < 0) %>% .$geneID

run_topGO <- function(deg, description){
  geneList <- setNames(as.integer(names(gene2GO) %in% deg), names(gene2GO))
  print(table(geneList))

  GOdata <- new("topGOdata",
                description = description,
                ontology = "BP",
                allGenes = geneList,
                geneSel = function(x) x == 1,
                nodeSize = 5,
                annot = annFUN.gene2GO,
                gene2GO = gene2GO)

  result <- runTest(GOdata, algorithm = "parentChild", statistic = "fisher")

  GenTable(GOdata, pvalue = result,
           topNodes = length(usedGO(GOdata))) %>%
    mutate(pvalue = as.numeric(gsub("<", "", pvalue)),
           Annotated = as.numeric(Annotated),
           Significant = as.numeric(Significant))
}

res_tableup   <- run_topGO(deg_up,   "LX28 Upregulated Gene GO enrichment")
res_tabledown <- run_topGO(deg_down, "LX28 Downregulated Gene GO enrichment")

write.table(res_tableup, file = file.path(BASE, "Data/LX28_topGO_up.txt"),
            quote = FALSE, sep = "\t", row.names = FALSE)
write.table(res_tabledown, file = file.path(BASE, "Data/LX28_topGO_down.txt"),
            quote = FALSE, sep = "\t", row.names = FALSE)

filter_terms <- function(tab){
  tab %>%
    filter(Annotated >= 5 & Annotated < 500) %>%  # adjust as needed
    group_by(Term) %>%
    slice_min(pvalue, n = 1) %>%  # keep only the most significant per Term
    ungroup() %>%
    arrange(pvalue)
}

# Plot top 20 terms
TopGO_plot <- function(df, title) {
  df %>%
    slice_head(n = 20) %>%
    ggplot(aes(x = -log10(pvalue),
               y = reorder(Term, -log10(pvalue)),
               size = Significant,
               color = -log10(pvalue))) +
    geom_point(alpha = 0.8) +
    scale_color_gradientn(
      colors = c("pink", "orchid", "purple", "purple4"),
      name = "-log10(p-value)"
    ) +
    scale_size_continuous(name = "# Significant Genes") +
    xlab("-log10(p-value)") +
    ylab("Biological Process") +
    ggtitle(title) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 8)
}

TopGO_plot(filter_terms(res_tableup), "GO Enrichment for Upregulated Genes in LX28") -> LX28topGODotsup
ggsave(LX28topGODotsup, file = file.path(plot_dir, "LX28topGODotsup.pdf"), w = 7, h = 5)

TopGO_plot(filter_terms(res_tabledown), "GO Enrichment for Downregulated Genes in LX28") -> LX28topGODotsdown
ggsave(LX28topGODotsdown, file = file.path(plot_dir, "LX28topGODotsdown.pdf"), w = 7, h = 5)
