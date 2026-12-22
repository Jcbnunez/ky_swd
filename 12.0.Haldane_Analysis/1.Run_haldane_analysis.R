#### Haldane analysis: rate of within-season change in CTmin
### - Haldanes between consecutive collections within the same growing season
###   (across-season intervals are excluded: generations over winter are unknown)
### - Sensitivity to the assumed number of generations per year (10, 14, 15, 16)
### - Test 1 (rapid change): are changes between consecutive collections larger
###   than sampling error? Welch's t-tests combined with Fisher's method
### - Test 2 (generation time): does the assumption change the distribution of
###   |haldanes|? Kruskal-Wallis test

library(tidyverse)
library(magrittr)
library(data.table)
library(lubridate)
library(ggbeeswarm)

### load data
pheno <- fread("Mean_CT_SD_CT_haldane.txt")

pheno %<>%
  mutate(
    Date = as.Date(Date, format = "%m/%d/%y"),
    yr = year(Date),
    # breeding-season clock: 1 May - 31 Dec (245 days)
    season_start = make_date(yr, 5, 1),
    breeding_day = as.numeric(Date - season_start)
  )

# ---------------------------
# 1. Consecutive within-season intervals
# ---------------------------
pheno %>%
  arrange(Locality, Date) %>%
  group_by(Locality) %>%
  mutate(
    prev_pool = lag(Sequenced_pool),
    prev_mean = lag(Mean_CTmin),
    prev_sd   = lag(SD_CTmin),
    prev_n    = lag(N),
    prev_day  = lag(breeding_day),
    prev_year = lag(yr)
  ) %>%
  ungroup() %>%
  filter(!is.na(prev_year), yr == prev_year) %>%
  mutate(
    interval = paste(prev_pool, Sequenced_pool, sep = "->"),
    days_apart = breeding_day - prev_day,
    diff = Mean_CTmin - prev_mean,
    sd_pooled = sqrt(((N - 1) * SD_CTmin^2 + (prev_n - 1) * prev_sd^2) /
                       (N + prev_n - 2))
  ) -> intervals

nrow(intervals)   # 11 within-season intervals

# ---------------------------
# 2. Haldanes under 10, 14, 15 and 16 generations per year
# ---------------------------
gens_per_year <- c(10, 14, 15, 16)

intervals %>%
  crossing(gpy = gens_per_year) %>%
  mutate(
    generations = days_apart * (gpy / 245),
    haldane = diff / (sd_pooled * generations),
    abs_haldane = abs(haldane)
  ) -> haldanes

haldanes %>%
  dplyr::select(Locality, interval, yr, days_apart, gpy, generations, haldane) %>%
  write.table(file = "haldanes_within_10_14_15_16.txt",
              quote = FALSE, sep = "\t", row.names = FALSE)

haldanes %>%
  group_by(gpy) %>%
  summarise(mean_abs_h = mean(abs_haldane),
            median_abs_h = median(abs_haldane),
            n = n())

# ---------------------------
# 3. Test 1 - rapid change: change between consecutive collections vs sampling error
#    (Welch's t-test from summary statistics; independent of generation time)
# ---------------------------
intervals %>%
  mutate(
    se = sqrt(SD_CTmin^2 / N + prev_sd^2 / prev_n),
    t = diff / se,
    df = se^4 / ((SD_CTmin^2 / N)^2 / (N - 1) + (prev_sd^2 / prev_n)^2 / (prev_n - 1)),
    p = 2 * pt(-abs(t), df)
  ) -> welch

welch %>% dplyr::select(Locality, interval, diff, t, df, p)
sum(welch$p < 0.05)   # intervals with significant change

fisher_chi2 <- -2 * sum(log(welch$p))
fisher_df   <- 2 * nrow(welch)
fisher_p    <- pchisq(fisher_chi2, df = fisher_df, lower.tail = FALSE)
c(chi2 = fisher_chi2, df = fisher_df, p = fisher_p)

# ---------------------------
# 4. Test 2 - does the assumed generation time change the rates?
# ---------------------------
kw <- kruskal.test(abs_haldane ~ factor(gpy), data = haldanes)
kw

# ---------------------------
# 5. Plot
# ---------------------------
haldanes %>%
  group_by(gpy) %>%
  summarise(m = mean(abs_haldane)) ->
  means

haldanes %>%
  ggplot(aes(x = factor(gpy), y = abs_haldane)) +
  geom_boxplot(width = 0.4, outlier.shape = NA, fill = "#cce3fd") +
  geom_quasirandom(width = 0.12, size = 2.5, color = "#257de0") +
  geom_text(data = means, aes(x = factor(gpy), y = m,
                              label = paste0("mean ", sprintf("%.2f", m))),
            nudge_x = 0.38, size = 3) +
  #annotate("text", x = 0.5, y = 0.8, hjust = 0, vjust = 1, size = 2.8,
  #         label = paste0("Change > sampling error: Fisher chi2(", fisher_df, ") = ",
  #                        sprintf("%.1f", fisher_chi2), ", P = ",
  #                        format(fisher_p, digits = 2),
  #                        "\nEffect of generation time: Kruskal-Wallis P = ",
  #                        sprintf("%.2f", kw$p.value))) +
  ylim(0, 0.8) +
  scale_x_discrete(expand = expansion(add = c(0.6, 0.9))) +
  labs(x = "Generations per year (May-December)",
       y = "|h| (SD per generation)",
       title = paste0("Within-season rates of CTmin change (n = ",
                      nrow(intervals), " intervals)")) +
  theme_classic() -> haldane_within_10_14_15_16

haldane_within_10_14_15_16
#ggsave(haldane_within_10_14_15_16, file = "haldane_within_10_14_15_16.pdf",
       #h = 4.2, w = 5.8)
