### Volcano plots of differential expression (all lines, and LX28 alone)
library(DESeq2)
library(tidyverse)
library(magrittr)
library(reshape2)

#### --- user settings ---
BASE <- "/gpfs2/scratch/cforman1/Projects/SWD_Thermal"
#### ---------------------

plot_dir <- file.path(BASE, "Plots")
dir.create(plot_dir, showWarnings = FALSE)

dds <- readRDS(file.path(BASE, "Data/ExpressionTable/ExpressionTable.rds"))

res_table <- function(line){
  results(dds, contrast = c("condition", paste0(line, "_E"), paste0(line, "_C"))) %>%
    as.data.frame() %>%
    mutate(gene.name = rownames(.), line = line)
}

joint_deffexp_dat <- bind_rows(lapply(c("BV6", "FC55", "LX13", "LX28"), res_table))

### genes significant (padj <= 0.01) in all four lines
joint_deffexp_dat %>%
  filter(padj <= 0.01) %>%
  dcast(gene.name ~ line, value.var = "padj") %>%
  .[complete.cases(.),] ->
  signif_in_all

save(signif_in_all, file = file.path(BASE, "signif_in_all.Rdata"))

### volcano plots, all lines
joint_deffexp_dat %>%
  ggplot(
    aes(
      x=log2FoldChange,
      y=-log10(padj),
      color = padj < 0.01
    )) + geom_point() +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = -log10(0.01)) +
  facet_grid(~line) +
  theme_classic() -> volcanoplot

ggsave(volcanoplot,
       file = file.path(plot_dir, "volcanoplot.pdf"),
       w = 12, h = 3.5)

### LX28 only
joint_deffexp_dat %>%
  filter(line == "LX28") %>%
  ggplot(
    aes(
      x=log2FoldChange,
      y=-log10(padj),
      color = padj < 0.01
    )) + geom_point() +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = -log10(0.01)) +
  labs(title = "Differential Expression in LX28") +
  theme_classic() -> LX28volcanoplot

ggsave(LX28volcanoplot,
       file = file.path(plot_dir, "LX28volcanoplot.pdf"),
       w = 6, h = 4)
