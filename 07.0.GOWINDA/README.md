# GO enrichment of outlier SNPs (GOwinda)

A small side analysis that tests whether the genes near outlier SNPs are enriched for particular Gene Ontology (GO) terms. It uses [GOwinda](https://sourceforge.net/projects/gowinda/), which corrects for gene length by permutation.

## Files

| File | Description |
|:--|:--|
| `parse_gowinda_files.R` | Prepares the GOwinda inputs: a GO term–to–gene table built from the NCBI *D. suzukii* annotation (`parsed_go_named.SWD.funcassione.txt`); the NCBI GTF, with chromosome names changed to match the SNP data (`gtf_gowind.swd.gtf`); the list of all tested SNPs (`c2_universe_snps.txt`); and the C2 outlier SNPs (`c2_top1perc_snps.txt`, P<sub>C2</sub> > 2) |
| `runGOwinda.txt` | GOwinda commands (gene mode, 100,000 simulations, at least 5 genes per term) for the C2 outliers, the CT<sub>min</sub> outliers, the T32 outliers, and the SNPs that are both CT<sub>min</sub> and T32 outliers. The CT<sub>min</sub> and T32 outlier lists come from the BayPass folder. |
