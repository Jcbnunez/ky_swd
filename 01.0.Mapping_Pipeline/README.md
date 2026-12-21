# Read mapping (KY Pool-Seq samples)

This folder maps the cleaned reads from each of the 20 Kentucky *D. suzukii* Pool-Seq samples onto the *IsoJap1* chromosome-level assembly. It produces one duplicate-free, indexed BAM file per sample, ready for SNP calling.

## Files

| Script | What it does | Input | Output |
|:--|:--|:--|:--|
| `1.map_fqs_to_bams.sh` | Maps each sample's reads with bwa-mem2, then uses samtools to fix mate information, sort, remove PCR duplicates, index and compute mapping statistics | Cleaned read pairs `<id>.clean.F.gz` / `<id>.clean.R.gz` in `Clean_Reads/` (from the read preprocessing step) | `bam_files_final/<id>.dedup.bam` with its `.bai` index; `bam_stats/<id>.dedup.bamstats` |

## Pipeline steps

For each sample (one SLURM array task each), the script runs these steps in order:

1. **Map:** `bwa-mem2 mem -M` maps the reads, adding a read group (ID, LB and SM set to the sample ID; PL set to ILLUMINA). The output is sorted by read name.
2. **Fix mates:** `samtools fixmate -rpcm` fills in the mate fields that `markdup` needs.
3. **Sort:** samtools sorts the reads by coordinate.
4. **Remove duplicates:** `samtools markdup -r` removes PCR duplicates.
5. **Index and summarize:** `samtools index` and `samtools stats` run on the final BAM.

The intermediate BAMs in `bam_files/`, `bam_files_fm/` and `bam_files_sort2/` are deleted as the script goes.

## Usage

```
sbatch 1.map_fqs_to_bams.sh
```

Each array task reads its sample ID from column 2 of `SampleId_metadata.txt`, skipping the header line.

## Requirements

- SLURM (written for the UVM VACC `bluemoon` partition)
- [bwa-mem2 v2.2.1](https://github.com/bwa-mem2/bwa-mem2)
- [samtools v1.19](http://www.htslib.org/)
- The *IsoJap1* reference assembly (`dsu_isojap1_chrlevel_ncbi.fa`), already indexed with `bwa-mem2 index`

Paths to software and data are hard-coded at the top of the script. Edit them to match your system.
