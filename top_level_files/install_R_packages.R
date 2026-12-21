### ky_swd: install and record the R environment
### Tested target: R 4.5.x with Bioconductor 3.22
### Usage (from the repository root):  Rscript install_R_packages.R

## ---- packages used across the repository ----
cran_pkgs <- c(
  # data handling and plotting
  "data.table", "tidyverse", "magrittr", "reshape2", "lubridate", "foreach",
  "patchwork", "viridis", "ggrepel", "ggbeeswarm", "gmodels", "psych",
  # maps and distances
  "rnaturalearth", "rnaturalearthdata", "sf", "geosphere",
  # population genomics
  "poolfstat", "FactoMineR", "factoextra",
  # phenotypes, weather and statistics
  "lme4", "lmerTest", "car", "emmeans", "nlme", "tseries", "nasapower",
  # installers and environment
  "remotes", "renv", "BiocManager"
)
bioc_pkgs   <- c("SeqArray", "DESeq2", "topGO", "GO.db")
github_pkgs <- c(genomalicious = "j-a-thia/genomalicious")

## ---- install anything missing ----
installed <- rownames(installed.packages())

new_cran <- setdiff(cran_pkgs, installed)
if (length(new_cran)) install.packages(new_cran)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
new_bioc <- setdiff(bioc_pkgs, installed)
if (length(new_bioc)) BiocManager::install(new_bioc, update = FALSE, ask = FALSE)

for (p in names(github_pkgs)) {
  if (!p %in% rownames(installed.packages())) remotes::install_github(github_pkgs[[p]])
}

## ---- record versions ----
pkgs <- c(cran_pkgs, bioc_pkgs, names(github_pkgs))

data.frame(
  package = pkgs,
  version = sapply(pkgs, function(p)
    tryCatch(as.character(packageVersion(p)), error = function(e) "not installed"))
) -> pkg_versions

cat(R.version.string, "\n")
cat("Bioconductor", as.character(BiocManager::version()), "\n")
print(pkg_versions, row.names = FALSE)

write.table(pkg_versions, file = "R_package_versions.txt",
            quote = FALSE, sep = "\t", row.names = FALSE)

## ---- lock the environment (optional; writes renv.lock) ----
# renv::init(bare = TRUE)
# renv::snapshot(packages = pkgs)
