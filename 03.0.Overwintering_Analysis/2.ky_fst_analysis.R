#########################
### Loading Libraries ###
#########################

library(tidyverse)
library(magrittr)
library(data.table)
library(reshape2)
library(poolfstat)

##################################################################################
######################
### Metadata - All ###
######################
##################################################################################

samps <- fread("/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023/2024_Joaquin_KY/swd.metadata.txt")

dat_f <- "/netfiles/nunezlab/D_suzukii_resources/Datasets/KY_2020_2023/2024_Joaquin_KY/auto.pooldata.new.rds"
auto_dat <- readRDS(dat_f)

sample.names <- auto_dat@poolnames

### SNP filters used for every subset
subset_pools <- function(idx){
  pooldata.subset(
    auto_dat,
    pool.index = idx,
    min.cov.per.pool = 10,
    max.cov.per.pool = 150,
    min.maf = 0.05,
    return.snp.idx = TRUE,
    verbose = TRUE
  )
}

### PCA loadings joined to metadata
pca_coords <- function(pca){
  pca$pop.loadings %>%
    as.data.frame() %>%
    mutate(sampleId_orig = rownames(.)) %>%
    left_join(samps, by = "sampleId_orig") %>%
    mutate(Year = year(as.Date(Collection_date)))
}

### pairwise FST matrix -> one row per pair (no diagonal, no duplicates),
### annotated with city, date, fruit and time between collections
info1 <- samps %>%
  dplyr::select(pop1 = sampleId_orig,
                city1 = city,
                date1 = Collection_date,
                fruit1 = fruit_type)
info2 <- samps %>%
  dplyr::select(pop2 = sampleId_orig,
                city2 = city,
                date2 = Collection_date,
                fruit2 = fruit_type)

fst_pairs <- function(fst, dataset){
  fst@PairwiseFSTmatrix %>%
    as.data.frame() %>%
    mutate(pop1 = rownames(.)) %>%
    reshape2::melt(id = "pop1", value.name = "fst",
                   variable.name = "pop2") %>%
    mutate(pop2 = as.character(pop2)) %>%
    filter(pop1 < pop2) %>%
    left_join(info1, by = "pop1") %>%
    left_join(info2, by = "pop2") %>%
    mutate(delta = abs(as.numeric(as.Date(date1) - as.Date(date2)))) %>%
    mutate(year1 = year(as.Date(date1))) %>%
    mutate(year2 = year(as.Date(date2))) %>%
    ### order-independent comparison label (e.g. always Berea_Lexington)
    mutate(comp = paste(pmin(city1, city2), pmax(city1, city2), sep = "_")) %>%
    mutate(dataset = dataset)
}

##################################################################################
#### Global PCA (KY20 excluded)
##################################################################################

all.set <- subset_pools(which(!sample.names %in% c("KY20")))

all.pca <- randomallele.pca(all.set, scale = FALSE)
pca.all <- pca_coords(all.pca)

save(pca.all, file = "pca.all.Rdata")

##################################################################################
#### North America PCA (KY11, KY17, KY20 excluded)
##################################################################################
samps %>%
  filter(continent == "North_America") %>%
  filter(!sampleId_orig %in% c("KY20","KY17", "KY11")) %>%
  .$sampleId_orig -> keep_NAM

Name.set <- subset_pools(which(sample.names %in% keep_NAM))

Name.pca <- randomallele.pca(Name.set, scale = FALSE)
pca.Name <- pca_coords(Name.pca)

save(pca.Name, file = "pca.Name.Rdata")

##################################################################################
#### Sample indices
##################################################################################
exclude <- c("KY20","KY17", "KY11")

ky.tag <- grep("KY", sample.names)
va.tag <- grep("VA", sample.names)

ky.tag.flt <- ky.tag[!sample.names[ky.tag] %in% exclude]

##################################################################################
############################
######### KY - All #########
##################################################################################

ky.set <- subset_pools(ky.tag.flt)
ky.set@readcoverage %>% colMeans()

pca.ran.ky <- randomallele.pca(ky.set, scale = FALSE)
PCA.coords.ky <- pca_coords(pca.ran.ky)

fst.ky <- compute.pairwiseFST(ky.set, method = "Anova")

fast_matrix.meta.ky <- fst_pairs(fst.ky, "Kentucky")

save(fast_matrix.meta.ky, file = "fst.matrix.meta.ky.exc201711.Rdata")

##################################################################################
###############
## VA - Pool ##
###############

va.set <- subset_pools(va.tag)
va.set@readcoverage %>% colMeans()

pca.ran.va <- randomallele.pca(va.set, scale = FALSE)
PCA.coords.va <- pca_coords(pca.ran.va)

fst.va <- compute.pairwiseFST(va.set, method = "Anova")

fast_matrix.meta.va <- fst_pairs(fst.va, "Virginia")

save(fast_matrix.meta.va, file = "fst.matrix.meta.va.Rdata")

################
## KY-VA Pool ##
################

kyva.set <- subset_pools(c(ky.tag.flt, va.tag))
kyva.set@readcoverage %>% colMeans()

pca.ran.kyva <- randomallele.pca(kyva.set, scale = FALSE)
PCA.coords.kyva <- pca_coords(pca.ran.kyva)

fst.kyva <- compute.pairwiseFST(kyva.set, method = "Anova")

fast_matrix.meta.kyva <- fst_pairs(fst.kyva, "Kentucky-Virginia") %>%
  mutate(states = case_when(
    comp %in% c("Berea_Berea", "Berea_Lexington", "Lexington_Lexington") ~ "Kentucky",
    comp == "Charlottesville_Charlottesville" ~ "Virginia",
    TRUE ~ "DifferentStates"
  ))

### objects used by 3.ky_fst_graphs.R
save(fast_matrix.meta.kyva, file = "fst.matrix.meta.kyva.exc201711.Rdata")
save(PCA.coords.kyva, file = "PCA.coords.kyva.exc201711.Rdata")
save(pca.ran.kyva, file = "pca.ran.kyva.exc201711.Rdata")
