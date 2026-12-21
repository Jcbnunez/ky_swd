library(tidyverse)
library(clusterProfiler)
library(org.Dm.eg.db)
library(DESeq2)
library(data.table)
library(topGO)
library(GO.db)



# Load differential expression table
ddsSWD <- readRDS(file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Data/ExpressionTable/ExpressionTable.rds")

# Load results from differential expression table
res_LX28 <- results(ddsSWD, contrast = c("condition", "LX28_E", "LX28_C"))

# Load suzukii GO annotation table
gofile <- fread("/netfiles/nunezlab/D_suzukii_resources/Annotations_and_GO/version_MG_INRA2024_genome/parsed_go_named.SWD.funcassione.txt")

# Filter for significance
#LX28signif <- res_LX28 %>% as.data.frame %>% filter(padj < 0.01)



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
C2res_LX28_df$geneID <- rownames(res_LX28_df)
C2res_LX28_df <- res_LX28_df[, c("geneID", setdiff(names(res_LX28_df), "geneID"))]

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
dsuz_stat <- merge(C2res_LX28_GO_sig, dsuz_go, by = "geneID")

# Create gene2GO list which is used in the topgo function 
gene2GO <- dsuz_go %>%
  filter(!is.na(GO) & GO != "") %>%
  group_by(geneID) %>%
  summarise(GO = list(unique(GO)), .groups = "drop") %>%
  with(setNames(GO, geneID))

# Split semicolon-separated GO terms
gene2GO <- lapply(gene2GO, function(x) unlist(strsplit(x, ";")))

# Create geneList for TopGO: 1 = DEG, 0 = not DEG
all_genes <- names(gene2GO)
geneList <- setNames(as.integer(all_genes %in% dsuz_stat$geneID), all_genes)

#Build TopGO pipeline 
GOdata <- new("topGOdata",
              description = "GO Enrichment for DEGs in LX28 and C2",
              ontology = "BP",
              allGenes = geneList,
              geneSel = function(x) x == 1,
              nodeSize = 5,
              annot = annFUN.gene2GO,
              gene2GO = gene2GO)

#test for enrichment 
result <- runTest(GOdata, algorithm = "parentChild", statistic = "fisher")

# Convert results to table
res_table <- GenTable(GOdata, classicFisher = result,
                      topNodes = length(usedGO(GOdata))) %>%
  mutate(classicFisher = as.numeric(classicFisher),
         Annotated = as.numeric(Annotated),
         Significant = as.numeric(Significant))

#plot!

filtered_GO_results <- res_table %>%
  filter(Annotated >= 5 & Annotated < 500) %>%  # adjust as needed
  group_by(Term) %>%
  slice_min(classicFisher, n = 1) %>%  # keep only the most significant per Term
  ungroup() %>%
  arrange(classicFisher)
  
  TopGO_plot <- function(df, title) {
  df %>%
    slice_head(n = 20) %>%
    ggplot(aes(x = -log10(classicFisher),
               y = reorder(Term, -log10(classicFisher)),
               size = Significant,
               color = -log10(classicFisher))) +
    geom_point(alpha = 0.8) +
    scale_color_gradientn(
      colors = c("pink", "orchid", "purple", "purple4"),
      name = "-log10(p-value)"
    ) +
    scale_size_continuous(name = "# Significant Genes") +
    xlab("-log10-classicFisher") +
    ylab("Biological Function") +
    ggtitle(title) +
    theme_minimal(base_size = 8) +
    coord_cartesian(clip = "off")
}

# Generate plot
topGO_plotC2 <- TopGO_plot(filtered_GO_results, "GO Enrichment for DEGs in C2")
ggsave(topGO_plots, file = "/gpfs2/scratch/cforman1/Projects/SWD_Thermal/Plots/C2LX28topGODots.png", w = 14)




# For C2 gene comparison
#lx28diffdata <- get(load("/gpfs2/scratch/jcnunez/Dsu.prelim.data/RNA_seq_exploration/lx28.diff.annot.Rdata"))

#lx28diffdata %>% filter(category == "C2") %>% .$gene.name -> C2_genes














