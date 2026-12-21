### Link LX28 differential expression to the Kentucky seasonal (C2) outliers
### Output lx28.diff.outliers.Rdata is used by 6.MakeFigure3.R (BayPass folder).
### The Lindley scan is computed on ONE ROW PER SNP; the VEP annotation
### (several rows per SNP) is joined afterwards for the gene-level summary.
library(tidyverse)
library(magrittr)
library(data.table)
source("/netfiles/nunezlab/Shared_Resources/Software/baypass_public/utils/baypass_utils.R")

#### --- user settings ---
annots   <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/Final_Datasets/annots.flt.Rdata"
adapt_dat <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/Final_Datasets/C2_BFct_BFT_df.allAnalyses.Rdata"
lx28_file <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/Cold_Tolerance_NickTeets/Differential_Expression_Tables/LX28_full.Rdata"
#### ---------------------

load(annots)
annots.flt$pos = as.numeric(annots.flt$pos)

adapt=get(load(adapt_dat))

#### one row per SNP
adapt %>%
  as.data.frame() %>%
  distinct(chr, pos, .keep_all = TRUE) %>%
  arrange(chr, pos) ->
  adapt.snp

### Lindley process on the KY seasonal C2 scan
seas.c2.ls.xi2=compute.local.scores(data.frame(adapt.snp[,c("chr","pos")]),
                                    snp.pi=adapt.snp$freqC2,
                                    snp.pvalue = adapt.snp$P_C2 ,
                                    xi=2)

seas.wins = seas.c2.ls.xi2$significant.windows

###### SNPs inside significant windows
setDT(adapt.snp)
setDT(seas.wins)

adapt.snp[, `:=`(beg = pos, end = pos)]
setkey(adapt.snp, chr, beg, end)
setkey(seas.wins, chr, beg, end)

hits.seas <- foverlaps(
  x = adapt.snp,
  y = seas.wins,
  by.x = c("chr", "beg", "end"),
  by.y = c("chr", "beg", "end"),
  type = "within",
  nomatch = NULL
)
seasonal.hits = unique(hits.seas$SNP_id)

adapt.snp[, KYseasonal_outlier := SNP_id %in% seasonal.hits]
adapt.snp[, `:=`(beg = NULL, end = NULL)]

#### add gene annotation (may give several rows per SNP)
adapt.snp %>%
  as.data.frame() %>%
  left_join(annots.flt, by = c("chr", "pos")) ->
  adapt.annot

#### LX28 differential expression
LX28_full <- get(load(lx28_file))

LX28_full %>%
  dplyr::select(gene.name,
                FC =log2FoldChange,
                padj = padj) %>%
  mutate(line = "lx28")->
  lx28.diff

#### gene-level outlier status
gene_outliers <- adapt.annot %>%
  filter(!is.na(Gene)) %>%
  filter(Gene != "-") %>%
  group_by(gene.name=Gene) %>%
  summarise(
    KYseasonal_outlier = any(KYseasonal_outlier == TRUE, na.rm = TRUE),
    Top1percentC = any(P_C2 > 3, na.rm = TRUE),   # any SNP with C2 p < 0.001
    .groups = "drop"
  )

left_join(gene_outliers, lx28.diff, by = "gene.name") %>%
  filter(!is.na(FC)) ->
  lx28.diff.outliers

save(lx28.diff.outliers, file = "lx28.diff.outliers.Rdata")
