### Chromosome-level enrichment of thermal outliers among KY seasonal outliers
### For each chromosome: are SNPs inside the KY seasonal (C2) Lindley windows
### enriched for T32 and CTmin outliers (BayPass BF >= 15)? (Fisher's exact tests)
### All computations are done on ONE ROW PER SNP.
library(tidyverse)
library(magrittr)
library(foreach)
library(data.table)
source("/netfiles/nunezlab/Shared_Resources/Software/baypass_public/utils/baypass_utils.R")

#### --- user settings ---
adapt_dat <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/Final_Datasets/C2_BFct_BFT_df.allAnalyses.Rdata"
bf_cut <- 15
#### ---------------------

adapt=get(load(adapt_dat))

#### one row per SNP
adapt %>%
  as.data.frame() %>%
  distinct(chr, pos, .keep_all = TRUE) %>%
  arrange(chr, pos) %>%
  dplyr::select(chr, pos, SNP_id, freq_in_KY = freqC2, P_C2, BF_T32, BF_ctmin) ->
  adapt.snp

#### Lindley process on the KY seasonal C2 scan
pdf("c2_xi2_manhattan.pdf", w = 8, h = 4)
seas.c2.ls.xi2=compute.local.scores(data.frame(adapt.snp[,c("chr","pos")]),
                                    snp.pi=adapt.snp$freq_in_KY,
                                    snp.pvalue = adapt.snp$P_C2 ,
                                    xi=2,manplot = T,main="xi=2; C2")
dev.off()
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

adapt.snp[, seas_lind := SNP_id %in% seasonal.hits]

#### Fisher's exact test: seasonal window (yes/no) x BF outlier (yes/no)
### SNPs with a missing BF are left out of that test.
fet_one <- function(dat, bf_col){
  dat <- dat[!is.na(dat[[bf_col]]), ]
  out <- dat[[bf_col]] >= bf_cut
  tab <- table(factor(dat$seas_lind, levels = c(TRUE, FALSE)),
               factor(out,           levels = c(TRUE, FALSE)))
  fet <- fisher.test(tab)
  data.frame(
    n_SNPs = nrow(dat),
    seas_outlier = tab["TRUE","TRUE"],
    OR = unname(fet$estimate),
    LCI = fet$conf.int[1],
    UCI = fet$conf.int[2],
    P = fet$p.value
  )
}

FETs.chrs <- foreach(chr.i=c("chr2L","chr2R", "chr3", "chr4" , "chrX"),
                     .combine="rbind",
                     .errorhandling="remove")%do%{

                       win.tmp <- adapt.snp[chr == chr.i]

                       rbind(
                         data.frame(chr = chr.i, var = "t32",   fet_one(win.tmp, "BF_T32")),
                         data.frame(chr = chr.i, var = "ctmin", fet_one(win.tmp, "BF_ctmin"))
                       )
                     }

FETs.chrs
write.table(FETs.chrs, file = "FETs_chrs.txt", quote = FALSE, sep = "\t", row.names = FALSE)

#### plot (chr4 excluded: too few SNPs)
FETs.chrs %>%
  filter(chr != "chr4") %>%
  ggplot(aes(
    x=chr,
    y=log2(OR),
    ymin=log2(LCI),
    ymax=log2(UCI),
    fill = var
  )) +
  geom_errorbar(
    width = 0.5,
    position=position_dodge(width=0.5)) +
  geom_point(size = 2.2,
             shape=21,
             position=position_dodge(width=0.5)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_fill_manual(values = c("steelblue","gold")) +
  theme_classic() -> FET_chrsplot

ggsave(FET_chrsplot, file = "FET_chrsplot.pdf",
       h=2.5, w = 3.5)
