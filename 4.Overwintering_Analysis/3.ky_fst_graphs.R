#########################
### Loading Libraries ###
#########################

library(tidyverse)
library(magrittr)
library(data.table)
library(rnaturalearth)
library(rnaturalearthdata)

world <- ne_countries(scale = "medium", returnclass = "sf")

### folder with the .Rdata objects saved by 2.ky_fst_analysis.R
in_dir <- "/Users/jcnunez/Library/CloudStorage/OneDrive-UniversityofVermont/Documents/GitHub/ky_swd/4.Overwintering_Analysis"
### folder for figures
root <- file.path(in_dir, "plots")
dir.create(root, showWarnings = FALSE)

load(file.path(in_dir, "fst.matrix.meta.ky.exc201711.Rdata"))
load(file.path(in_dir, "fst.matrix.meta.kyva.exc201711.Rdata"))
load(file.path(in_dir, "PCA.coords.kyva.exc201711.Rdata"))
load(file.path(in_dir, "pca.ran.kyva.exc201711.Rdata"))
load(file.path(in_dir, "pca.all.Rdata"))
load(file.path(in_dir, "pca.Name.Rdata"))

##################################################################################
### Global and North American PCAs
##################################################################################

pca.all %>%
  separate(Range, into = c("range","cont"), sep = "_") ->
  pca.all.rng

pca.all.rng %>%
  ggplot(aes(
    x = V1,
    y = V2,
    shape = range,
    fill = continent
  )) + geom_point(size = 2.9) +
  scale_shape_manual(values = 21:22) +
  theme_classic() -> glob_pca12
ggsave(glob_pca12, file = file.path(root, "glob_pca12.pdf"), w = 5, h = 4)

set.seed(1)
ggplot(data = world) +
  geom_sf(fill = "grey70") +
  coord_sf(xlim = c(-160, 160), ylim = c(-60, 60), expand = FALSE) +
  geom_jitter(data = pca.all.rng,
              color = "black",
              aes(
                x = long,
                y = lat,
                fill = V1,
                shape = range
              ), alpha = 0.9, size = 3.5) +
  scale_fill_gradient2(low = "steelblue", high = "firebrick",
                       midpoint = 0.1) +
  scale_shape_manual(values = 21:22) +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(panel.grid.major = element_line(color = gray(.5), linetype = "dashed", linewidth = 0.2)) ->
  glob_pc1_map
ggsave(glob_pc1_map, file = file.path(root, "glob_pc1_map.pdf"), w = 8, h = 4)


pca.Name %>%
  ggplot(aes(
    x = V1,
    y = V2,
    fill = province
  )) + geom_point(size = 2.9, shape = 21, alpha = 0.7) +
  scale_fill_manual(values = c(
    "orange4","brown","purple","navy","red","springgreen","gold","cyan"
  )) +
  theme_classic() -> name_pca12
ggsave(name_pca12, file = file.path(root, "name_pca12.pdf"), w = 5, h = 4)

set.seed(1)
ggplot(data = world) +
  geom_sf(fill = "grey70") +
  coord_sf(xlim = c(-160, -50), ylim = c(15, 50), expand = FALSE) +
  geom_jitter(data = pca.Name,
              color = "black",
              aes(
                x = long,
                y = lat,
                fill = V1
              ), alpha = 0.9, size = 3.5, shape = 21) +
  scale_fill_viridis_c() +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(panel.grid.major = element_line(color = gray(.5), linetype = "dashed", linewidth = 0.2)) ->
  name_pc1_map
ggsave(name_pc1_map, file = file.path(root, "name_pc1_map.pdf"), w = 7, h = 3.5)

### does PC1 follow geography in North America?
lm(V1 ~ long*lat, data = pca.Name) %>% anova

##################################################################################
### Figure a: FST vs days apart
##################################################################################

### comp labels are already order-independent (e.g. Berea_Lexington)
fast_matrix.meta.ky %>%
  mutate(M1 = month(as.Date(date1))) %>%
  mutate(M2 = month(as.Date(date2))) ->
  fst_ow_dat

fst_ow_dat %>%
  filter(comp == "Berea_Lexington") %>%
  summarise(m.FST = mean(fst))

fst_ow_dat %>%
  filter(comp == "Berea_Lexington") %>%
  group_by(same_year = year1 == year2) %>%
  summarise(m.FST = mean(fst))

fst_ow_dat %>%
  filter(comp == "Berea_Lexington") %>%
  group_by(same_year = year1 == year2, same_month = M1 == M2) %>%
  summarise(m.FST = mean(fst))

fst_ow_dat %>%
  filter(comp == "Lexington_Lexington") %>%
  group_by(year1, year2) %>%
  summarise(m.FST = mean(fst, na.rm = T))


fst_ow_dat %>%
  ggplot(aes(
    x = delta,
    y = fst,
    color = comp
  )) +
  geom_point(shape = 21, fill = "grey", size = 3.5) +
  geom_smooth(method = "lm") +
  facet_wrap(. ~ comp) +
  scale_color_manual(values = c("steelblue","grey2","navyblue")) +
  labs(x = "Days apart", y = "FST") +
  theme_classic() +
  theme(legend.position = "none") -> fst_slope_ky
ggsave(fst_slope_ky, file = file.path(root, "fst_slope_ky.pdf"), w = 8, h = 2.3)

for(cc in c("Berea_Lexington", "Berea_Berea", "Lexington_Lexington")){
  print(cc)
  lm(fst/(1 - fst) ~ delta, data = filter(fst_ow_dat, comp == cc)) %>%
    summary %>% print
}

### within a year: FST vs months apart
fst_ow_dat %>%
  mutate(deltaM = abs(M1 - M2)) %>%
  mutate(deltaY = abs(year1 - year2)) %>%
  filter(deltaY == 0) %>%
  ggplot(aes(
    x = deltaM,
    y = fst,
    color = comp
  )) +
  geom_point(shape = 21, fill = "grey", size = 3.5) +
  geom_smooth(method = "lm") +
  facet_wrap(. ~ comp) +
  scale_color_manual(values = c("steelblue","grey2","navyblue")) +
  labs(x = "Months apart (same year)", y = "FST") +
  theme_classic() +
  theme(legend.position = "none") -> fst_month_ky
ggsave(fst_month_ky, file = file.path(root, "fst_month_ky.pdf"), w = 8, h = 2.3)

##################################################################################
### Figure b: within growing season vs overwinter
##################################################################################

fast_matrix.meta.ky %>%
  mutate(samey = if_else(year1 == year2,
                         "Within Growing Season",
                         "Overwinter")) -> dat_ow

dat_ow %>%
  filter(comp %in% c("Berea_Berea","Lexington_Lexington")) %>%
  ggplot(aes(
    x = comp,
    y = fst,
    fill = samey)) +
  geom_boxplot(alpha = 0.7) +
  scale_fill_manual(values = c("darkslateblue","firebrick")) +
  labs(x = NULL, y = "FST") +
  theme_classic() +
  theme(legend.position = "none") -> fst_box_ky
ggsave(fst_box_ky, file = file.path(root, "fst_box_ky.pdf"), w = 3, h = 4)

wilcox.test(fst ~ samey, data = filter(dat_ow, comp == "Berea_Berea"))
wilcox.test(fst ~ samey, data = filter(dat_ow, comp == "Lexington_Lexington"))

##################################################################################
### Figure c: within Kentucky vs Kentucky-Virginia
##################################################################################

fast_matrix.meta.kyva %>%
  filter(states != "Virginia") %>%
  mutate(states = if_else(states == "Kentucky",
                          "Within Kentucky",
                          "Between Kentucky and Virginia")) %>%
  ggplot(aes(
    x = states,
    y = fst
  )) +
  geom_boxplot() +
  labs(x = NULL, y = bquote(F[ST]),
       title = expression("c.) F"[ST]~" of Within State vs Different State Populations")) +
  theme_classic() +
  theme(legend.position = "none") -> fst_box_kyva
ggsave(fst_box_kyva, file = file.path(root, "fst_box_kyva.pdf"), w = 3, h = 4)

fast_matrix.meta.kyva %>%
  filter(states == "DifferentStates") %>%
  summarise(m.FST = mean(fst))

fast_matrix.meta.kyva %>%
  filter(states == "Kentucky") %>%
  summarise(m.FST = mean(fst, na.rm = T))

##################################################################################
### Figure d: KY + VA PCA
##################################################################################
city_labels <- c("Berea" = "Berea (KY)",
                 "Charlottesville" = "Charlottesville (VA)",
                 "Lexington" = "Lexington (KY)")

PCA.coords.kyva %>%
  ggplot(aes(
    x = V1,
    y = V2,
    fill = city
  )) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(size = 5, shape = 21) +
  scale_fill_manual(values = c("Berea" = "steelblue",
                               "Charlottesville" = "orange",
                               "Lexington" = "navyblue"),
                    labels = city_labels) +
  labs(
    x = paste0("Component 1 (", round(pca.ran.kyva$perc.var[1], 1), "%)"),
    y = paste0("Component 2 (", round(pca.ran.kyva$perc.var[2], 1), "%)"),
    title = "d.) PCA - Sampling Sites",
    fill = NULL) +
  theme_classic() -> PCA12_kyva
ggsave(PCA12_kyva, file = file.path(root, "PCA12_kyva.pdf"), w = 8, h = 4)

### PC7 through time (Kentucky samples)
PCA.coords.kyva %>%
  filter(province == "Kentucky") ->
  ky_data.pca

ky_data.pca %>%
  ggplot(aes(
    x = as.Date(Collection_date),
    y = V7
  )) +
  geom_point(size = 2.9, shape = 21, aes(fill = city)) +
  geom_smooth(method = "lm", se = F, linetype = "dashed", color = "black") +
  scale_fill_manual(values = c("Berea" = "steelblue", "Lexington" = "navyblue")) +
  labs(x = "Collection date", y = "PC7", fill = NULL) +
  theme_classic() -> PCA_year_kyva
ggsave(PCA_year_kyva, file = file.path(root, "PCA_year_kyva.pdf"), w = 5, h = 3.5)

lm(V7 ~ as.factor(Year)*city, data = ky_data.pca) %>% anova
