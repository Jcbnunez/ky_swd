### Seasonal and yearly FST as a function of winter bottleneck strength
### Reads the SLiM allele-frequency output (one file per winter temperature),
### summarizes population size through time, and computes pairwise FST
### between sampled cycles within each replicate.

library(foreach)
library(data.table)
library(tidyverse)
library(psych)
library(poolfstat)
library(magrittr)

### folder with the SLiM output files (AF.bwt*.txt)
wd <- "C:/Users/andre/Desktop/GitHub/suzukii_FST"
setwd(wd)

files <- list.files(pattern = "^AF\\.bwt.*\\.txt$", full.names = TRUE)
files <- files[1:8]   # winter temperatures -0.1 to -0.8 (AF.bwt90 not used)

alldf <- foreach(file = files, .combine = bind_rows) %do% {

  tmpdf <- fread(file)

  colnames(tmpdf) <- c("rep","cycle","pos","id","freq","wt","season","y","tS","tW","N")

  tmpdf$source <- basename(file)

  return(tmpdf)
}
setDT(alldf)

### sanity check: one row per replicate x cycle x mutation in each file
alldf[, .N, by = .(source, rep, cycle, id)][N > 1] %>% nrow()

#####
##### --- Population size
#####
alldf %>%
  filter(cycle != 1) %>%
  group_by(cycle, wt) %>%
  summarize(N = mean(N)) %>%
  ggplot(
    aes(
      x=cycle,
      y=N,
      color=as.character(wt)
    )) + geom_line() +
  labs(color = "Winter temp") +
  theme_classic() -> coarse_demographic_N

ggsave(coarse_demographic_N, file = "coarse_demographic_N.pdf",
       w= 9, h = 4)

alldf %>%
  filter(cycle != 1) %>%
  group_by(wt, season, rep) %>%
  summarize(Ne = harmonic.mean(N)) %>%
  ggplot(
    aes(
      x=as.character(wt),
      y=Ne,
      color=season
    )) + geom_violin() +
  labs(x = "Winter temp", y = "Harmonic mean N") +
  theme_classic() -> coarse_seasonal_drops

ggsave(coarse_seasonal_drops, file = "coarse_seasonal_drops.pdf",
       w= 9, h = 4)

###
alldf %>%
  filter(cycle != 1) %>%
  group_by(wt, rep) %>%
  summarize(NeHarm = harmonic.mean(N)) %>%
  ggplot(
    aes(
      x=as.character(wt),
      y=NeHarm,
    )) + geom_violin() +
  labs(x = "Winter temp", y = "Harmonic mean N") +
  theme_classic() -> coarse_seasonal_drops_delta

ggsave(coarse_seasonal_drops_delta, file = "coarse_seasonal_drops_delta.pdf",
       w= 9, h = 4)

#####
##### --- Create wide-form (cycles as columns)
#####
alldf[, cycle_col := cycle]
alldf[, pool_name := paste(season, y, cycle_col, sep = "_")]

samp_df <- alldf[cycle_col != 1, ]
n_cycles <- samp_df[, .(n_cyc = uniqueN(cycle_col)), by = .(rep, wt)]

### SNP-level filter: keep mutations present in every sampled cycle of a replicate
### (lost or fixed mutations drop out of the SLiM output) with mean frequency 0.05-0.95.
### Filtering whole SNPs avoids turning single low/high values into zeros.
samp_df[, `:=`(n_obs = .N, mean_freq = mean(freq)), by = .(rep, wt, id)]
samp_df <- merge(samp_df, n_cycles, by = c("rep", "wt"))
mafdf <- samp_df[n_obs == n_cyc & mean_freq >= 0.05 & mean_freq <= 0.95, ]

wide_df <- dcast(
  mafdf,
  rep + pos + id + wt ~ pool_name,
  value.var = "freq"
)

### population size of each sampled cycle (pool), by replicate and winter temp
pool_N <- samp_df[, .(N = mean(N)), by = .(rep, wt, pool_name)]

####
#r, w
alldf$wt %>% unique -> ws
alldf$rep %>% unique -> rs

outres =
  foreach(r=rs, .combine="rbind")%do%{
    foreach(w=ws, .combine="rbind")%do%{

      wide_df %>%
        filter(wt == w) %>%
        filter(rep == r) %>%
        select(!c(rep, pos, id, wt)) ->
        tmp_slice

      ### drop cycle columns not sampled in this replicate (all NA)
      tmp_slice <- tmp_slice[, colSums(!is.na(tmp_slice)) > 0, with = FALSE]

      COV = 1000
      num_rows=dim(tmp_slice)[1]
      num_cols=dim(tmp_slice)[2]

      #### Create pool object
      cov_artificial = matrix(rep(COV, num_rows * num_cols),
                              nrow = num_rows,
                              ncol = num_cols)

      ### number of individuals per pool, matched to the column names
      N_rw <- pool_N[rep == r & wt == w]
      pool_sizes <- N_rw$N[match(colnames(tmp_slice), N_rw$pool_name)]
      stopifnot(!any(is.na(pool_sizes)))

      pool <- new("pooldata",
                  npools=dim(tmp_slice)[2], #### Rows = Number of pools
                  nsnp=dim(tmp_slice)[1], ### Columns = Number of SNPs
                  refallele.readcount=as.matrix(ceiling(tmp_slice*COV)),
                  readcoverage=cov_artificial,
                  poolsizes=pool_sizes * 2,
                  poolnames = colnames(tmp_slice))


      fst.out <- compute.pairwiseFST(pool, method = "Anova")

      fst.out@values %>%
        as.data.frame() %>%
        mutate(comp = rownames(.)) %>%
        separate(comp, into = c("samp1","samp2"), sep = "\\;") %>%
        separate(samp1, into = c("season1","year1","cycle1"), sep = "_") %>%
        separate(samp2, into = c("season2","year2","cycle2"), sep = "_") %>%
        mutate(deltay=abs(as.numeric(year1)-as.numeric(year2))) %>%
        mutate(deltaC=abs(as.numeric(cycle1)-as.numeric(cycle2))) %>%
        filter(deltay==0) %>%
        group_by(paste(season1,season2)) %>%
        summarize(medFST = median(`Fst Estimate`),
                  meanFST = mean(`Fst Estimate`),
                  varFST = var(`Fst Estimate`),
        ) -> seas_fst

      fst.out@values %>%
        as.data.frame() %>%
        mutate(comp = rownames(.)) %>%
        separate(comp, into = c("samp1","samp2"), sep = "\\;") %>%
        separate(samp1, into = c("season1","year1","cycle1"), sep = "_") %>%
        separate(samp2, into = c("season2","year2","cycle2"), sep = "_") %>%
        mutate(deltay=abs(as.numeric(year1)-as.numeric(year2))) %>%
        mutate(deltaC=abs(as.numeric(cycle1)-as.numeric(cycle2))) %>%
        group_by(deltay) %>%
        summarize(medFST = median(`Fst Estimate`),
                  meanFST = mean(`Fst Estimate`),
                  varFST = var(`Fst Estimate`),
        ) -> deltay_fst

      reshape2::melt(seas_fst) -> mel1
      names(mel1)[1] = "comparison"
      mel1 %<>% mutate(type = "seasonal", r = r, w =w)
      reshape2::melt(deltay_fst, id = "deltay") -> mel2
      names(mel2)[1] = "comparison"
      mel2 %<>% mutate(type = "yearly", r = r, w =w)

      rbind(mel1, mel2) -> o

      return(o)
    }}


outres %>%
  filter(variable == "medFST") %>%
  ggplot(
    aes(
      x= comparison,
      y= value,
      color = as.character(w)
    )) + geom_boxplot() +
  facet_wrap(~type, scales = "free") +
  labs(y = "Median FST", color = "Winter temp") +
  theme_classic() -> coarse_boxplots_all

ggsave(coarse_boxplots_all, file = "coarse_boxplots_all.pdf",
       w= 9, h = 4)
