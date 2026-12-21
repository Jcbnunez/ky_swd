### Co-localization of invasiveness and adaptive tracking SWD
### Local scores (Lindley process) and outlier flags are computed on ONE ROW PER SNP;
### the VEP annotation (several rows per SNP) is joined only at the end.
library(tidyverse)
library(magrittr)
library(data.table)
library(poolfstat)
source("/netfiles/nunezlab/Shared_Resources/Software/baypass_public/utils/baypass_utils.R")

annots <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/Final_Datasets/annots.flt.Rdata"
load(annots)
annots.flt$pos = as.numeric(annots.flt$pos)

### Invasion scans (Camus et al. 2024)
inva_dat="/netfiles/nunezlab/D_suzukii_resources/Datasets/2024_Camus_et_al_MolEcol_Invasiveness/res.baypass.pi_xtx_c2.rds"
inva=readRDS(inva_dat)
names(inva)[c(1,2)] = c("chr", "pos")

inva %>%
  filter(chr %in% c("chr2L","chr2R","chr3","chrX")) %>%
  distinct(chr, pos, .keep_all = TRUE) %>%
  arrange(chr, pos) ->
  inva

### Kentucky scans (C2, BF CTmin, BF T32)
adapt_dat="/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/Final_Datasets/C2_BFct_BFT_df.allAnalyses.Rdata"
adapt=get(load(adapt_dat))

### one row per SNP: KY scans + invasion scans (no annotation yet)
adapt %>%
  as.data.frame() %>%
  distinct(chr, pos, .keep_all = TRUE) %>%
  left_join(inva[,c("chr", "pos","M_P", "C2_AM", "C2_EU", "C2_WW")],
            by = c("chr", "pos")) %>%
  arrange(chr, pos) ->
  adapt_inva

stopifnot(!any(duplicated(adapt_inva[, c("chr","pos")])))

### Adaptive Tracking (KY seasonality)
png("c2-xi2.png")
seas.c2.ls.xi2=compute.local.scores(data.frame(adapt_inva[,c("chr","pos")]),
                                  snp.pi=adapt_inva$freqC2,
                                  snp.pvalue = adapt_inva$P_C2 ,
                                  xi=2,manplot = T,main="xi=2; C2")
dev.off()

### Invasive in NAme
png("c2.invaAM-xi2.png")
inv.c2.ls.xi2=compute.local.scores(data.frame(inva[,c("chr","pos")]),
                                      snp.pi=inva$M_P,
                                      snp.pvalue = inva$C2_AM ,
                                      xi=2,manplot = T,main="xi=2; AMinva_C2")
dev.off()

### Invasive in EUr
png("c2.invaEU-xi2.png")
invEU.c2.ls.xi2=compute.local.scores(data.frame(inva[,c("chr","pos")]),
                                   snp.pi=inva$M_P,
                                   snp.pvalue = inva$C2_EU ,
                                   xi=2,manplot = T,main="xi=2; EUinva_C2")
dev.off()

save(inv.c2.ls.xi2, file = "lindley.InvasionAM.Rdata")
save(invEU.c2.ls.xi2, file = "lindley.InvasionEU.Rdata")
save(seas.c2.ls.xi2, file = "lindley.SeasonalityKY.Rdata")

inv.wins = inv.c2.ls.xi2$significant.windows
invEU.wins = invEU.c2.ls.xi2$significant.windows
seas.wins = seas.c2.ls.xi2$significant.windows

###### find overlaps (SNP-level table)
setDT(adapt_inva)
setDT(inv.wins)
setDT(invEU.wins)
setDT(seas.wins)

# SNPs become 1 bp intervals
adapt_inva[, `:=`(beg = pos, end = pos)]
setkey(adapt_inva, chr, beg, end)
setkey(inv.wins, chr, beg, end)
setkey(invEU.wins, chr, beg, end)
setkey(seas.wins, chr, beg, end)

snps_in_windows <- function(wins){
  foverlaps(
    x = adapt_inva,
    y = wins,
    by.x = c("chr", "beg", "end"),
    by.y = c("chr", "beg", "end"),
    type = "within",
    nomatch = NULL
  )$SNP_id %>% unique()
}

inv.hits      = snps_in_windows(inv.wins)
invEU.hits    = snps_in_windows(invEU.wins)
seasonal.hits = snps_in_windows(seas.wins)

adapt_inva[, `:=`(
  seas_lind  = SNP_id %in% seasonal.hits,
  inv_lind   = SNP_id %in% inv.hits,
  invEU_lind = SNP_id %in% invEU.hits
)]
adapt_inva[, `:=`(beg = NULL, end = NULL)]

### SNP-level summary
adapt_inva[, .(N_SNPs = .N,
               seasonal = sum(seas_lind),
               NAme_inv = sum(inv_lind),
               EU_inv = sum(invEU_lind))]

##### Join annotation at the end (may give several rows per SNP)
adapt_inva %>%
  as.data.frame() %>%
  left_join(annots.flt, by = c("chr", "pos")) ->
  adapt_inva.annot

### annotated table without outlier flags (as before)
adapt_inva.annot %>%
  select(
    chr,
    pos,
    SNP_id,
    freq_in_KY=freqC2,
    freq_in_INV=M_P,
    P_C2,
    BF_T32,
    BF_ctmin,
    C2_AM,
    C2_EU,
    C2_WW,
    Allele,
    Gene,
    Feature,
    Feature_type,
    Consequence,
    cDNA_position,
    CDS_position,
    Protein_position,
    Amino_acids,
    Codons,
    Existing_variation,
    Extra
  ) -> adapt_inva.clean

save(adapt_inva.clean,
     file = "AdaptiveTrackingSNPs_w_InvasiveSNPs.annot.Rdata")

### Final object (same columns as before).
### NOTE: rows are SNP x annotation; use distinct(SNP_id, .keep_all = TRUE)
### before counting SNPs (e.g., Fisher tests in 1.1).
adapt_inva.annot %>%
  select(
    chr,
    pos,
    SNP_id,
    freq_in_KY=freqC2,
    freq_in_InvasionSet=M_P,
    P_C2,
    BF_T32,
    BF_ctmin,
    C2_AM,
    C2_EU,
    C2_WW,
    Allele,
    Gene,
    Feature,
    Feature_type,
    Consequence,
    cDNA_position,
    CDS_position,
    Protein_position,
    Amino_acids,
    Codons,
    Existing_variation,
    Extra,
    KYseasonal_outlier=seas_lind,
    NAme_invasion_outlier=inv_lind,
    Europe_invasion_outlier=invEU_lind
  ) -> adapt_inva.final

save(adapt_inva.final,
     file = "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/Final_Datasets/C2_BFct_BFT_df.Invsasion_outliers.allAnalyses.Rdata"
)
