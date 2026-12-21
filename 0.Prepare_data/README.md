# Read preprocessing (KY Pool-Seq samples)

This folder holds the SLURM scripts that prepare the raw Illumina reads from the 20 Kentucky *D. suzukii* Pool-Seq samples. They merge the sequencing runs for each sample, screen the reads for contamination with CLARK, and quality-trim them with fastp.

Each script is a SLURM job array with one task per sample. The sample ID for each task is taken from column 2 of `SampleId_metadata.txt` (after skipping the header line).

## Files

| Script | What it does | Input | Output |
|:--|:--|:--|:--|
| `1.0.merge_reads.sh` | Joins each sample's reads from the two sequencing rounds (`KY_NTeets_2020_2021` and `KY_round3`) into one forward and one reverse file | Raw R1/R2 `fastq.gz` files from both runs | `<id>.F.merged.fastq.gz`, `<id>.R.merged.fastq.gz` |
| `2.0.clark_cleaning.sh` | Contamination screen: fastp merges the read pairs and converts them to FASTA, then CLARK and CLARK-l classify each read against a Drosophila target database | Merged reads in `Reads_Merged/` | Per-read classifications in `res_clark/` and `res_clarkl/` (gzipped CSV); summaries at k-mer minimums of 1 and 5 and confidence thresholds of 0.90 and 0.95 in `*/summaries/`; fastp reports in `res_clark*_jsons/` |
| `3.0.clean_reads.sh` | Adapter and quality trimming of the merged read pairs with fastp | Merged reads in `Reads_Merged/` | `<id>.clean.F.gz`, `<id>.clean.R.gz` in `Clean_Reads/` |

## Run order

```
sbatch 1.0.merge_reads.sh       # then move the outputs into Reads_Merged/
sbatch 2.0.clark_cleaning.sh    # QC only: Step 3 does not use its results
sbatch 3.0.clean_reads.sh       # cleaned reads go on to mapping
```

## Requirements

- SLURM (written for the UVM VACC `bluemoon` partition)
- [fastp](https://github.com/OpenGene/fastp)
- [CLARK v1.3](http://clark.cs.ucr.edu/), its `summary_csv.awk` helper, and `gawk`
- A prebuilt CLARK database (`droso_clean_db`) and its target file (`target_clean.txt`)

Paths to software and data are hard-coded at the top of each script. Edit them to match your system.
