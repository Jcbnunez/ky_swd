### spatio temporal FST analysis
### Pairwise FST among North American samples, annotated with
### geographic distance and time between collections.
library(tidyverse)
library(magrittr)
library(data.table)
library(poolfstat)
library(geosphere)
library(patchwork)
####

##### Inputs
samps <- fread("/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/2024_Joaquin_KY/swd.metadata.txt")
dat_f <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/2024_Joaquin_KY/all.pooldata.new.rds"
all_dat <- readRDS(dat_f)
load("/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023_BAYPASS_MG/2024_Joaquin_KY/snp_info.Rdata")

### samples to leave out (KY20 = lab-reared F4 descendants)
exclude <- c("KY20")

### sample 50,000 autosomal SNPs
set.seed(123)

snp_info %>%
  filter(Chromosome != "chrX") %>%
  slice_sample(n = 50000) ->
  snp_info.slice

snp_info %>%
  filter(snp_id %in% snp_info.slice$snp_id) %>%
  mutate(rs.id = rownames(.)) %>%
  separate(remove = F, rs.id, into = c("feat", "index"),
           sep = "s") ->
  snp_info.df.sampled ###<--- SNPs be here!

##### North American samples
samps %>%
  filter(continent == "North_America") %>%
  filter(!sampleId_orig %in% exclude) %>%
  .$sampleId_orig -> select_samps

### pool.index must refer to the order of pools in the pooldata object
FST_loci <-
  pooldata.subset(
    all_dat,
    pool.index = which(all_dat@poolnames %in% select_samps),
    snp.index = as.numeric(snp_info.df.sampled$index),
    return.snp.idx = TRUE,
    verbose = TRUE
  )

fst.NAme <- compute.pairwiseFST(FST_loci, method = "Anova")

### one row per pair (upper triangle only, no diagonal)
pairwise_df <- fst.NAme@PairwiseFSTmatrix %>%
  as.data.frame() %>%
  rownames_to_column("pop1") %>%
  pivot_longer(
    cols = -pop1,
    names_to = "pop2",
    values_to = "FST"
  ) %>%
  filter(pop1 < pop2)

####
samps %>%
  dplyr::select(
    pop1 = sampleId_orig,
    lat1 = lat,
    long1 = long,
    city1 = city,
    date1 = Collection_date
  ) -> samps1
samps %>%
  dplyr::select(
    pop2 = sampleId_orig,
    lat2 = lat,
    long2 = long,
    city2 = city,
    date2 = Collection_date
  ) -> samps2
####

pairwise_df %>%
  left_join(samps1, by = "pop1") %>%
  left_join(samps2, by = "pop2") %>%
  mutate(
    distance_km = distHaversine(
      cbind(long1, lat1),
      cbind(long2, lat2)
    ) / 1000,
    days_apart = abs(
      as.numeric(as.Date(date1) - as.Date(date2))
    ),
    years_apart = abs(
      as.numeric(format(as.Date(date1), "%Y")) -
        as.numeric(format(as.Date(date2), "%Y"))
    ),
    ### order-independent city pair label
    city_pair = paste(pmin(city1, city2), pmax(city1, city2)),
    FST_lin = FST / (1 - FST)
  ) -> pairwise_df.annot

#### within-site comparisons, same year vs one year apart
pairwise_df.annot %>%
  filter(
    city1 %in% c("Lexington", "Berea"),
    city1 == city2,
    years_apart %in% 0:1
  ) -> within_site

within_site %>%
  group_by(city1, years_apart) %>%
  summarise(medFST = median(FST_lin))

### reference lines: median within-site FST/(1-FST), same year and 1 year apart
within_site %>%
  group_by(years_apart) %>%
  summarise(medFST = median(FST_lin)) ->
  ref_lines
ref_lines

#### plots -- time
within_site %>%
  ggplot(
    aes(
      fill = as.factor(years_apart),
      y = FST_lin,
      x = city1
    )
  ) + geom_boxplot() +
  ylim(0, 0.22) +
  labs(x = NULL, y = "FST/(1-FST)", fill = "Years apart") +
  theme_classic() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.8, 0.8)
  ) -> time_fst
ggsave(time_fst, file = "time_fst.pdf")

#### plots -- KY vs VA
pairwise_df.annot %>%
  filter(
    city_pair %in% c("Charlottesville Lexington", "Berea Charlottesville")
  ) %>%
  ggplot(
    aes(
      y = FST_lin,
      x = city_pair
    )
  ) + geom_boxplot() +
  ylim(0, 0.22) +
  labs(x = NULL, y = "FST/(1-FST)") +
  theme_classic() -> spac_fst_short
ggsave(spac_fst_short, file = "spac_fst_short.pdf")

#### plots -- space (one point per city pair: median FST, distance between sites)
pairwise_df.annot %>%
  filter(city1 != city2) %>%
  group_by(city_pair) %>%
  summarise(
    distance_km = median(distance_km),
    FST_lin = median(FST_lin)
  ) %>%
  ggplot(
    aes(
      x = distance_km,
      y = FST_lin
    )
  ) +
  geom_hline(yintercept = ref_lines$medFST, linetype = "dashed") +
  geom_smooth(method = "lm", se = F) +
  geom_point(size = 3, shape = 21, fill = "grey") +
  ylim(0, 0.22) +
  labs(x = "Distance (km)", y = "FST/(1-FST)") +
  theme_classic() -> spac_fst_long
ggsave(spac_fst_long, file = "spac_fst_long.pdf")

#### combined figure
time_fst + spac_fst_short + spac_fst_long +
  plot_layout(widths = c(0.6, 0.6, 1.6)) -> spac_fst
ggsave(spac_fst, file = "spac_fst.pdf", w = 11.5, h = 3)
