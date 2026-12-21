### GO enrichment (topGO) of genes differentially expressed in LX28 (padj < 0.01)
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

# Significant DEGs
deg <- tested %>% filter(padj < padj_cut) %>% .$geneID

# geneList for topGO: 1 = DEG, 0 = not DEG
geneList <- setNames(as.integer(names(gene2GO) %in% deg), names(gene2GO))
table(geneList)

# topGO
GOdata <- new("topGOdata",
              description = "GO Enrichment for DEGs in LX28",
              ontology = "BP",
              allGenes = geneList,
              geneSel = function(x) x == 1,
              nodeSize = 5,
              annot = annFUN.gene2GO,
              gene2GO = gene2GO)

result <- runTest(GOdata, algorithm = "parentChild", statistic = "fisher")

# Results table (p-values reported as "< 1e-30" are converted to 1e-30)
res_table <- GenTable(GOdata, pvalue = result,
                      topNodes = length(usedGO(GOdata))) %>%
  mutate(pvalue = as.numeric(gsub("<", "", pvalue)),
         Annotated = as.numeric(Annotated),
         Significant = as.numeric(Significant))

write.table(res_table, file = file.path(BASE, "Data/LX28_topGO_results.txt"),
            quote = FALSE, sep = "\t", row.names = FALSE)

filtered_GO_results <- res_table %>%
  filter(Annotated >= 5 & Annotated < 500) %>%  # adjust as needed
  group_by(Term) %>%
  slice_min(pvalue, n = 1) %>%  # keep only the most significant per Term
  ungroup() %>%
  arrange(pvalue)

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

TopGO_plot(filtered_GO_results, "GO Enrichment for DEGs in LX28") -> LX28topGODots
ggsave(LX28topGODots, file = file.path(plot_dir, "LX28topGODots.pdf"), w = 7, h = 5)
