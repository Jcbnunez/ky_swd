# RNA-seq: cold-exposure gene expression (line LX28)

This folder holds the RNA-seq pipeline for the *D. suzukii* cold-tolerance experiment (in collaboration with Nick Teets). It takes the raw reads through quality control, trimming, mapping to the IsoJap1 genome and gene counts, then tests for differential expression between cold-exposed (E) and control (C) flies with DESeq2. The DE genes are then used for GO enrichment and linked to the Kentucky seasonal (C2) outliers.

Four lines were sequenced (BV6, FC55, LX13 and LX28; 3 replicates per condition), and all are fitted in the same DESeq2 model. **Only line LX28 is used in the paper.**

## Pipeline

| Step | Script | What it does | Output (in `$BASE/Data/`) |
|:--|:--|:--|:--|
| 1 | `01_run_fastqc.sh` | FastQC on the raw reads | `01_fastqc_raw/` |
| 2 | `02_run_trimmomatic.sh` | Paired-end trimming with Trimmomatic (`LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36`) | `02_trimmed/` |
| 3 | `03_run_fastqc_trimmed.sh` | FastQC on the trimmed reads | `03_fastqc_trimmed/` |
| 4 | `04_createindex.sh` | Builds the HISAT2 index of the IsoJap1 assembly (run once) | `$BASE/SWD_Genome/hisat2_index/` |
| 5 | `05_run_hisat2.sh` | Maps reads with HISAT2, producing a sorted, indexed BAM per sample | `04_alignments/` |
| 6 | `06_Bam_sort.sh` | *Optional.* Re-sorts the BAMs for Qualimap (Step 5 BAMs are already sorted) | `05_BAM_sorted/` |
| 7 | `07_Qualimap.sh` | Mapping QC with Qualimap `bamqc` | `06_BAM_QC/` |
| 8 | `08_run_featurecounts.sh` | Gene-level read counts with featureCounts (all samples, one table) | `07_counts/gene_counts.txt` |
| 9 | `09_countsqc.sh` | Prints the featureCounts assignment summary | `07_counts/gene_counts_summary.txt` |
| — | `multiqc.sh` | MultiQC reports for the raw reads, trimmed reads and counts | `MultiQC_*/` |
| 10 | `10_makedeseqobject.R` | Builds the DESeq2 object (design `~ condition`, 8 groups), filters low-count genes, and tests E vs C in each line | `ExpressionTable/ExpressionTable.rds` |
| 11 | `LX_signif.R` | Full and significant (padj ≤ 0.01) result tables for LX28 (and LX13), with gene symbols from `dsuz_genes.txt` | `$BASE/LX28_full.Rdata`, `$BASE/signif_in_LX28.Rdata` |
| 12 | `11_GO_Enrichment_SWD.R` | topGO enrichment (biological process, parent–child Fisher test) of LX28 DE genes. Gene universe = expressed genes with GO annotations. | `LX28_topGO_results.txt`, `Plots/LX28topGODots.pdf` |
| 13 | `12_GO_Enrichment_UpDown_SWD.R` | The same, separately for up- and down-regulated LX28 genes | `LX28_topGO_up.txt`, `LX28_topGO_down.txt`, plots |
| 14 | `Semantic_Enrichment.R` | Groups the GO terms annotated to LX28 DE genes by semantic similarity (rrvgo), for all DE genes and for those in the C2 gene set | `GO_sem.sim_*.Rdata`, `Plots/*_heatmap.pdf` |
| 15 | `COLOCALIZE_plus_AdaptTrack.R` | Flags genes containing Kentucky seasonal (C2 Lindley-window) outlier SNPs and joins them to the LX28 DE results. Used for Figure 3 (`6.MakeFigure3.R` in the BayPass folder). | `lx28.diff.outliers.Rdata` |
| — | `extra.code.plot.R` | Volcano plots (all lines and LX28), plus genes significant in all four lines | `Plots/volcanoplot.pdf`, `Plots/LX28volcanoplot.pdf` |

Other files:
- `dsuz_genes.txt`: gene symbol ↔ NCBI GeneID table (two columns, tab-separated). Gene IDs throughout the pipeline are NCBI GeneIDs, the `gene_id` in the GTF.

## What you need to change

1. **Paths.** Each script has a `--- user settings ---` block at the top. Set `BASE` (the project folder) and, where present, the raw-data, genome, GTF and GO-annotation paths. All other folders are created under `$BASE/Data/` automatically.
2. **Sample lists.** Three files are needed:
   - `Data/LineNames.txt`: one raw FASTQ file per line, for Step 1.
   - `Data/LineBases.txt`: one sample base name per line, for Step 2. The reads must be named `<base>_1.fq.gz` and `<base>_2.fq.gz`.
   - `Data/LineBasesSingle.txt`: one sample per line, for Steps 5–7.
3. **SLURM array sizes.** Set `--array=1-N` in Steps 1, 2 and 5–7 to match the number of lines in the corresponding sample list. Also adjust the partition, memory, time and `module load` names to your cluster.
4. **Sample conditions (Step 10).** Conditions are assigned by the order of the count-table columns, which is the alphabetical order of the BAM files. The script prints a sample-to-condition table; check that it's right before using the results.
5. **Library strandedness (Step 8).** Set `STRAND` (0 = unstranded) to match the library prep. With Subread ≥ 2.0.2, also add `--countReadPairs`.
6. **External inputs.**
   - **Steps 11 and 15:** `COLOCALIZE_plus_AdaptTrack.R` reads `LX28_full.Rdata` from the lab's shared folder. Copy the file made by `LX_signif.R` there, or point `lx28_file` to it. It also needs the BayPass results (`C2_BFct_BFT_df.allAnalyses.Rdata`), the VEP annotation (`annots.flt.Rdata`) and `baypass_utils.R`.
   - **Step 14:** `Semantic_Enrichment.R` needs a C2 gene list (`c2_file`).

## Requirements

- **Command-line tools:** FastQC, Trimmomatic, HISAT2, SAMtools, Qualimap, Subread (featureCounts) and MultiQC.
- **R packages:** `DESeq2`, `tidyverse`, `data.table`, `magrittr`, `reshape2`, `topGO`, `GO.db`, `rrvgo` and `org.Dm.eg.db`.
- **Reference files:** the IsoJap1 genome FASTA, the GTF (`gtf_gowind.swd.gtf`) and the GO annotation (`parsed_go_named.SWD.funcassione.txt`), all from the GO enrichment folder.
