# Analysis of Kentucky samples

This document summarizes result from the new analysis of 20 Pool-Seq samples of *D. suzukii* originating from Kentucky (KY) together with additional publicly available Pool-Seq samples representative of worldwide populations (used for global genetic diversity analyses). The two main difference comparaed to original analyses are:

- inclusion of four samples from Virginia
- calling with *FreeBayes* but adding the option *-E -1* to avoid clumping of SNPs into larger haplotypes. This allows retrieving more SNPs (and less multi-allelic haplotypes)

As detailed in [Table 1](#tbl-detsample), KY samples consisted of individuals directly emerging from fruits collected in the wild (blackberry, raspberry or pokewee) except for one sample KY20 that consisted of fourth-generation descendants of individuals emerging from a Blackberry sample.

|              | Id           | lat      |   long    |   continent   |   country   | city              | province          | Collection_date        | fruit_type                   | nFlies | nmales | fly_type | sampling_strategy | seq_platform  | Range        | SRA_Accession |                           reference                           |
|:-------------|:-------------|:---------|:---------:|:-------------:|:-----------:|:------------------|:------------------|:-----------------------|:-----------------------------|:------:|:------:|:--------:|:------------------|:--------------|:-------------|:--------------|:-------------------------------------------------------------:|
| BR-Pal       | BR-Pal       | -27.7200 | -52.1700  | South_America |   Brazil    | Porto Alegre      | Brazil            | 2014-07                | NA                           |   50   |   33   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260033   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| CN-Bei       | CN-Bei       | 40.0000  | 116.3500  |     Asia      |    China    | Beijing           | Beijing           | 2014-06                | NA                           |   50   |   11   |   wild   | trap              | HS2500(PE125) | NAT          | SRR10260017   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| CN-Lia       | CN-Lia       | 42.9600  | 125.0900  |     Asia      |    China    | Liaoyuan city     | Jilin             | 2014-08                | NA                           |   50   |   40   |   wild   | trap              | HS2500(PE125) | NAT          | SRR10260016   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| CN-Shi       | CN-Shi       | 23.7000  | 102.4800  |     Asia      |    China    | Shiping           | Yunnan            | 2014-06;08             | NA                           |   50   |   47   |   wild   | trap              | HS2500(PE125) | NAT          | SRR10260024   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| DE-Dos       | DE-Dos       | 49.4500  |  8.6600   |    Europe     |   Germany   | Dossenheim        | Baden-Wurttemberg | 2015-08                | NA                           |   50   |   42   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260021   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| ES-Bar       | ES-Bar       | 41.3600  |  1.9600   |    Europe     |    Spain    | Barcelona         | Catalonia         | 2014-07                | NA                           |   50   |   50   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260019   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| FR-Cor       | FR-Cor       | 42.3500  |  9.0000   |    Europe     |   France    | Lozzi             | Corsica           | 2016-08                | NA                           |   50   |   25   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260018   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| FR-Lez       | FR-Lez       | 43.7000  |  3.8300   |    Europe     |   France    | Montpellier       | Occitania         | 2014-07                | NA                           |  100   |   50   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260015   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| FR-Par       | FR-Par       | 48.8400  |  2.3600   |    Europe     |   France    | Paris             | Ile-de-France     | 2016-11                | NA                           |  100   |   50   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260014   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| FR-Run       | FR-Run       | -21.1500 |  55.6400  |    Africa     |   France    | La Réunion Island | Saint-Denis       | 2016-09                | NA                           |  100   |   50   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260013   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| IT-Tre       | IT-Tre       | 46.0400  |  11.1500  |    Europe     |    Italy    | Trento            | Trentino          | 2014-09                | NA                           |  100   |   60   |   wild   | trap              | HS2500(PE125) | Invasive_EUR | SRR10260034   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| JP-Kan       | JP-Kan       | 36.5000  | 136.6000  |     Asia      |    Japan    | Kanazawa          | Ishikawa          | 2019-10                | NA                           |  212   |  183   |   wild   | trap              | NS6000(PE150) | NAT          | SRR24598921   |             FENG *et al.* ([2024](#ref-Feng2024))             |
| JP-Sap2      | JP-Sap2      | 43.1100  | 141.2400  |     Asia      |    Japan    | Sapporo           | NA                | 2019-08-XX             | NA                           |  151   |  127   |   wild   | trap              | NS6000(PE150) | NAT          | SRR24598920   |             FENG *et al.* ([2024](#ref-Feng2024))             |
| JP-Sap       | JP-Sap       | 43.0500  | 141.3500  |     Asia      |    Japan    | Sapporo           | Hokkaido          | 2014-07;2016-09        | NA                           |   50   |   46   |   wild   | trap              | HS2500(PE125) | NAT          | SRR10260023   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| JP-Tok       | JP-Tok       | 35.6400  | 139.3700  |     Asia      |    Japan    | Tokyo             | Kanto             | 2016-06                | NA                           |   50   |   10   |   wild   | trap              | HS2500(PE125) | NAT          | SRR10260022   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| KY10         | KY10         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2021-08-25             | Pokeweed                     |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY11         | KY11         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2020-07-17             | Blackberry                   |   26   |   13   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY12         | KY12         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2020-08-26             | Pokeweed                     |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY13         | KY13         | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2020-09-09             | Raspberry                    |   20   |   10   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY14         | KY14         | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2020-10-17             | Pokeweed/Raspberry           |   20   |   10   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY15         | KY15         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2022-07-26             | Blackberry                   |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY16         | KY16         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2022-09-06             | Pokeweed                     |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY17         | KY17         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2022-10-16             | Pokeweed                     |   20   |   10   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY18         | KY18         | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2022-07-26             | Blackberry                   |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY19         | KY19         | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2022-09-09             | Raspberry                    |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY1          | KY1          | 37.5683  | -84.2867  | North_America |     USA     | Lexington         | Kentucky          | 2023-07-19             | Blackberry                   |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY20         | KY20         | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2023-07-21             | Blackberry                   |   40   |   20   |    F4    | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY2          | KY2          | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2023-08-21             | Raspberry                    |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY3          | KY3          | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2023-10-03             | Pokeweed/Raspberry           |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY4          | KY4          | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2023-07-21             | Blackberry                   |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY5          | KY5          | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2023-10-05             | Pokeweed                     |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY6          | KY6          | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2021-07-24             | Blackberry                   |   20   |   10   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY7          | KY7          | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2021-09-05             | Raspberry                    |   40   |   20   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY8          | KY8          | 37.9731  | -84.5378  | North_America |     USA     | Lexington         | Kentucky          | 2021-11-05             | Pokeweed                     |   32   |   16   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| KY9          | KY9          | 37.5683  | -84.2867  | North_America |     USA     | Berea             | Kentucky          | 2021-07-14             | Blackberry                   |   22   |   11   |   wild   | Fruit sample      | G4            | Invasive_AME | TBD           |                              TBD                              |
| Poo-AR-Gol   | AR-Gol       | -42.0200 | -71.5200  | South_America |  Argentina  | Golondrinas       | Chabut            | 2023-02                | NA                           |  100   |  100   |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR29639537   |            CAMUS *et al.* ([2024](#ref-Camus2024))            |
| Poo-CH-Del   | CH-Del       | 47.3700  |  7.3500   |    Europe     | Switzerland | Delemont          | Jura              | 2014-10                | NA                           |   58   |   30   |   wild   | trap              | NS6000(PE250) | Invasive_EUR | SRR26544765   |            CAMUS *et al.* ([2024](#ref-Camus2024))            |
| Poo-DE-Jen   | DE-Jen       | 50.9300  |  11.5600  |    Europe     |   Germany   | Jena              | Thuringia         | 2016-09                | NA                           |  100   |   0    |   wild   | trap              | NS6000(PE250) | Invasive_EUR | SRR29639538   |            CAMUS *et al.* ([2024](#ref-Camus2024))            |
| Poo-RS-Zaj   | RS-Zaj       | 44.4500  |  19.2500  |    Europe     |   Serbia    | Zaja ca           | Loznica           | 2020-09                | NA                           |  100   |  100   |   wild   | trap              | NS6000(PE250) | Invasive_EUR | SRR26544764   |            CAMUS *et al.* ([2024](#ref-Camus2024))            |
| PT-CP21      | PT-CP21      | 41.0540  |  -8.2800  |    Europe     |  Portugal   | Castelo de Paiva  | NA                | 2021-09-XX             | NA                           |   80   |   40   |   wild   | trap              | NA            | Invasive_EUR | SRR28145941   |            SARIO *et al.* ([2024](#ref-Sario2024))            |
| US-CAOx      | US-CAOx      | 34.1500  | -119.1300 | North_America |     USA     | Oxnard            | California        | 2018-11                | NA                           |  100   |   0    |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR24598919   |             FENG *et al.* ([2024](#ref-Feng2024))             |
| US-Col       | US-Col       | 40.5700  | -105.0900 | North_America |     USA     | Fort Collins      | Colorado          | 2015-09                | NA                           |   50   |   26   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260032   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| US-Haw       | US-Haw       | 19.6700  | -155.4700 | North_America |     USA     | Hilo              | Hawaii            | 2016-06                | NA                           |   50   |   25   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260031   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| US-Nca       | US-Nca       | 35.7000  | -80.6200  | North_America |     USA     | Raleigh           | North Carolina    | 2016-10                | NA                           |  100   |   50   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260030   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| US-Sdi       | US-Sdi       | 32.7200  | -117.1600 | North_America |     USA     | San Diego         | California        | 2014-05                | NA                           |   50   |   32   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260029   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| US-Sok       | US-Sok       | 45.2200  | -123.0700 | North_America |     USA     | Dayton            | Oregon            | 2014-10                | NA                           |   75   |   55   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260028   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| US-Vir17-VA1 | US-Vir17-VA1 | 37.9900  | -78.4700  | North_America |     USA     | Charlottesville   | Virginia          | 2017-07-20             | FieldCollected (Peach/Apple) |   36   |   11   |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR14476475   |                              TBD                              |
| US-Vir17-VA2 | US-Vir17-VA2 | 37.9900  | -78.4700  | North_America |     USA     | Charlottesville   | Virginia          | 2017-09-28             | FieldCollected (Peach/Apple) |   37   |   24   |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR14476474   |                              TBD                              |
| US-Vir18-VA3 | US-Vir18-VA3 | 37.9900  | -78.4700  | North_America |     USA     | Charlottesville   | Virginia          | 2018-07-19             | FieldCollected (Peach/Apple) |   32   |   16   |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR14476473   |                              TBD                              |
| US-Vir18-VA4 | US-Vir18-VA4 | 37.9900  | -78.4700  | North_America |     USA     | Charlottesville   | Virginia          | 2018-09-06             | FieldCollected (Peach/Apple) |   46   |   40   |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR14476472   |                              TBD                              |
| US-Wat       | US-Wat       | 36.9000  | -121.7500 | North_America |     USA     | Watsonville       | California        | 2014-10                | NA                           |   50   |   46   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260026   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |
| US-Wis2      | US-Wis2      | 42.9100  | -89.4400  | North_America |     USA     | Oregon            | Wisconsin         | 2018-06-XX::2018-08-XX | NA                           |  109   |   0    |   wild   | trap              | NS6000(PE150) | Invasive_AME | SRR24598918   |             FENG *et al.* ([2024](#ref-Feng2024))             |
| US-Wis       | US-Wis       | 42.9700  | -89.6900  | North_America |     USA     | Barneveld         | Wisconsin         | 2016-11                | NA                           |   75   |   30   |   wild   | trap              | HS2500(PE125) | Invasive_AME | SRR10260025   | OLAZCUAGA *et al.* ([2020](#ref-olazcuaga_whole-genome_2020)) |

Table 1: Details on the Whole-Genome Sequence samples selected for the study.

# 1 Mapping onto the *IsoJap1* chromosome-level assembly and SNP calling

WGS data from the Kentucky samples were mapped onto the *IsoJap1* chromosome-level assembly by Joaquin lab who provided the resulting *bam* files. For other samples, WGS data were first filtered using *fastp* \[v0.23.2; CHEN *et al.* ([2018](#ref-ChenFastp2018))\] run with default options to remove contaminating adapter sequences and trim for poor quality bases (i.e., with a phred quality score <15). Read pairs with either one read containing more than 40% low-quality bases or more than 5 N bases were removed. The filtered reads were then mapped onto the new chromosome-level IsoJap1 assembly ([CAMUS *et al.* 2024](#ref-Camus2024)), complemented with the complete mitochondrial sequence of *D. suzukii* (GenBank Accession ID: *KU588141*) and the complete sequence for the Wolbachia endosymbiont (wRI strain) of *D. simulans* (NCBI ID: *GCA_000022285*), a Wolbachia strain closely related to that of *D. suzukii* one ([TURELLI *et al.* 2018](#ref-Turelli2018)), using the default options of *bwa-mem2* \[v2.2.1; VASIMUDDIN *et al.* ([2019](#ref-Vasimuddin2019))\]. PCR duplicates were further removed using the *view* and *markdup* programs of *SAMtools* \[v1.19; LI *et al.* ([2009](#ref-LiSamtools2009))\].

The mean realized coverages described in [Table 2](#tbl-realizedcov) was finally estimated using *mosdepth* \[v0.3.6; PEDERSEN and QUINLAN ([2017](#ref-Pedersen2018))\] with the option *-Q 20* to ignore reads with low mapping quality.

|              | A      | X      |   Y   |    M     |   W   |
|:-------------|:-------|:-------|:-----:|:--------:|:-----:|
| BR-Pal       | 62.78  | 47.37  | 6.54  | 1598.92  | 9.23  |
| CN-Bei       | 82.65  | 76.69  | 4.23  | 2580.44  | 61.93 |
| CN-Lia       | 59.20  | 37.67  | 9.24  | 7270.40  | 40.02 |
| CN-Shi       | 58.56  | 31.76  | 12.08 | 5905.37  | 48.25 |
| DE-Dos       | 70.37  | 44.90  | 13.44 | 46545.20 | 35.37 |
| ES-Bar       | 66.56  | 34.11  | 17.24 | 6193.04  | 11.09 |
| FR-Cor       | 60.89  | 51.92  | 4.77  | 3454.83  | 16.76 |
| FR-Lez       | 74.03  | 58.43  | 6.95  | 2275.75  | 11.21 |
| FR-Par       | 61.33  | 49.24  | 7.45  | 4624.78  | 2.31  |
| FR-Run       | 78.15  | 60.83  | 7.02  | 5327.58  | 23.14 |
| IT-Tre       | 60.34  | 44.51  | 9.13  | 21602.00 | 12.83 |
| JP-Kan       | 105.55 | 71.61  | 19.66 | 25108.40 | 21.93 |
| JP-Sap2      | 96.67  | 62.41  | 16.67 | 6072.55  | 6.39  |
| JP-Sap       | 73.23  | 37.49  | 16.78 | 9082.81  | 4.26  |
| JP-Tok       | 57.75  | 51.23  | 3.18  | 7773.94  | 14.99 |
| KY10         | 33.88  | 28.23  | 2.64  |   0.00   | 0.00  |
| KY11         | 29.18  | 22.20  | 2.58  |   0.00   | 0.00  |
| KY12         | 27.63  | 20.84  | 2.83  |   0.00   | 0.00  |
| KY13         | 28.19  | 21.90  | 2.75  |   0.00   | 0.00  |
| KY14         | 32.67  | 25.77  | 2.73  |   0.00   | 0.00  |
| KY15         | 34.86  | 31.74  | 2.07  |   0.00   | 0.00  |
| KY16         | 30.04  | 25.48  | 2.51  |   0.00   | 0.00  |
| KY17         | 32.41  | 27.57  | 2.71  |   0.00   | 0.00  |
| KY18         | 28.94  | 23.96  | 2.21  |   0.00   | 0.00  |
| KY19         | 35.70  | 30.15  | 3.05  |   0.00   | 0.00  |
| KY1          | 39.84  | 33.70  | 3.16  |   0.00   | 0.00  |
| KY20         | 38.57  | 32.82  | 2.83  |   0.00   | 0.00  |
| KY2          | 36.97  | 30.34  | 3.37  |   0.00   | 0.00  |
| KY3          | 33.97  | 29.44  | 3.73  |   0.00   | 0.00  |
| KY4          | 35.60  | 29.18  | 2.84  |   0.00   | 0.00  |
| KY5          | 35.58  | 30.56  | 2.59  |   0.00   | 0.00  |
| KY6          | 30.85  | 27.01  | 1.99  |   0.00   | 0.00  |
| KY7          | 39.31  | 32.03  | 3.18  |   0.00   | 0.00  |
| KY8          | 37.98  | 31.56  | 3.10  |   0.00   | 0.00  |
| KY9          | 33.12  | 29.37  | 2.43  |   0.00   | 0.00  |
| AR-Gol       | 53.17  | 27.05  | 14.96 | 13229.80 | 0.02  |
| CH-Del       | 61.58  | 49.23  | 8.54  | 12101.20 | 5.33  |
| DE-Jen       | 50.26  | 49.60  | 0.92  | 11254.40 | 8.73  |
| RS-Zaj       | 45.80  | 23.31  | 13.32 | 6757.43  | 2.11  |
| PT-CP21      | 81.90  | 65.06  | 9.14  | 13362.20 | 2.58  |
| US-CAOx      | 42.94  | 43.71  | 0.43  | 9780.01  | 0.34  |
| US-Col       | 66.83  | 52.55  | 6.55  | 14251.10 | 1.12  |
| US-Haw       | 79.46  | 62.12  | 6.27  | 7756.25  | 1.53  |
| US-Nca       | 61.05  | 48.01  | 5.38  | 4326.44  | 3.65  |
| US-Sdi       | 73.79  | 54.28  | 7.61  | 7085.77  | 2.80  |
| US-Sok       | 54.75  | 34.18  | 10.76 | 11429.80 | 12.83 |
| US-Vir17-VA1 | 315.19 | 271.06 | 29.58 | 5269.50  | 2.76  |
| US-Vir17-VA2 | 26.34  | 17.85  | 4.44  | 1189.08  | 0.95  |
| US-Vir18-VA3 | 23.90  | 18.23  | 3.04  | 1750.32  | 1.21  |
| US-Vir18-VA4 | 94.51  | 54.38  | 24.41 |  389.83  | 4.85  |
| US-Wat       | 59.69  | 33.56  | 10.64 | 5104.49  | 15.39 |
| US-Wis2      | 33.60  | 32.85  | 0.40  | 18360.90 | 1.08  |
| US-Wis       | 65.67  | 52.06  | 6.33  | 12957.80 | 0.41  |

Table 2: Realized coverage of all the Whole-Genome Sequence samples. Mean coverages were estimated with *mosdepth* \[v0.3.6; PEDERSEN and QUINLAN ([2017](#ref-Pedersen2018))\] using the *bam* files obtained from the mapping of the filtered raw reads on the new IsoJap1 chromosome-level assembly ([CAMUS *et al.* 2024](#ref-Camus2024)) complemented with the complete mitochondrial sequence of *D. suzukii* (GenBank Accession ID: *KU588141*) and the complete sequence for the Wolbachia endosymbiont (wRI strain) of *D. simulans* (NCBI ID: *GCA 000022285*); for the i) autosomes (A) consisting of chr2L, chr2R, chr3, and chr4 chromosomes; ii) X-chromosome; iii) Y chromosome; iv) the Mitochondria (M), and v) Wolbachia (W). Note that coverages for Mito and wRI is null for all KY samples since mapping was carried out on the IsoJap1 without the Mito and wRI sequences.

Note that the number of males in the pool sample was (roughly) inferred from the ratio of autosomal and X coverages. As shown in [Figure 1](#fig-poolsizes), the declared number of males may be inaccurate for some samples (including KY ones) but this may not be that problematic.

![](figures/KY_analysis_github/fig01.png)

Figure 1: Comparison of the ratio of coverages and haploid sample sizes of the 20 KY Pool-Seq and other worlwide *D. suzukii* samples.

Variant calling was performed on the *chr2L*, *chr2R*, *chr3* and *chr4* autosomes and the *chrX* chromosome using the Haplotype Caller implemented in *FreeBayes* \[v1.3.6; GARRISON and MARTH ([2012](#ref-Garrison2012))\], which does not require realignment around indels and base recalibration, jointly considering all 19 Pool-Seq and 4 Ind-Seq alignment files from *D. suzukii* samples, with the following options *-K -C 1 -F 0.01 -G 5 -E -1 –limit-coverage 500 -n 4 -m 30 -q 20*. To improve computational efficiency, variant calling was performed in parallel on a computer grid for the 590 non-overlapping 250 kb windows covering the chosen autosomes. The resulting vcf files were reordered and concatenated using the *view* and *concat* programs of *bcftools* \[v1.17; DANECEK *et al.* ([2021](#ref-danecek_twelve_2021))\].

# 2 Structuring of genetic diversity

A complete pooldata object was generated as follows and saved in the *all.pooldata.rds* object was further subdivided according to chromosome type.

``` r
all.pooldata=vcf2pooldata(vcf.file=paste0(wd,"/jn.bamlist.new.freebayes.noclump.vcf.gz"),
                          poolsizes = pool.sizes[,1],poolnames = rownames(pool.sizes),min.rc=2,min.maf=0.005)
saveRDS(all.pooldata,file="all.pooldata.new.rds")

tmp.snpsel=which(all.pooldata@snp.info$Chromosome %in% c("chr2L","chr2R","chr3","chr4"))
auto.pooldata=pooldata.subset(all.pooldata,snp.index = tmp.snpsel,min.cov.per.pool = 5,cov.qthres.per.pool = c(0,0.999))
saveRDS(auto.pooldata,file="auto.pooldata.new.rds")

tmp.snpsel=which(all.pooldata@snp.info$Chromosome %in% c("chrX"))
X.pooldata=pooldata.subset(all.pooldata,snp.index = tmp.snpsel,min.cov.per.pool = 5,cov.qthres.per.pool = c(0,0.999))
X.pooldata@poolsizes=pool.sizes[,2]
saveRDS(X.pooldata,file="X.pooldata.new.rds")
```

## 2.1 Autosomes

### 2.1.1 PCA

As shown, no surprise, KY samples are closely reated to other North-Eastern American samples!

#### 2.1.1.1 all samples

```
 * * * PoolData Object * * * 
 * Number of SNPs   =  6299920 
 * Number of Pools  =  53 
 * Pool Names       :
 BR-Pal; CN-Bei; CN-Lia; CN-Shi; DE-Dos; ES-Bar; FR-Cor; FR-Lez; FR-Par; FR-Run; IT-Tre; JP-Kan; JP-Sap2; JP-Sap; JP-Tok; KY10; KY11; KY12; KY13; KY14; KY15; KY16; KY17; KY18; KY19; KY1; KY20; KY2; KY3; KY4; KY5; KY6; KY7; KY8; KY9; AR-Gol; CH-Del; DE-Jen; RS-Zaj; PT-CP21; US-CAOx; US-Col; US-Haw; US-Nca; US-Sdi; US-Sok; US-Vir17-VA1; US-Vir17-VA2; US-Vir18-VA3; US-Vir18-VA4; US-Wat; US-Wis2; US-Wis
 * * * * * * * * * * * * * * 
```

![](figures/KY_analysis_github/fig02.png)

Figure 2: Random allele PCA of the 20 KY Pool-Seq and other worlwide *D. suzukii* samples.

#### 2.1.1.2 Only continental America

```
 * * * PoolData Object * * * 
 * Number of SNPs   =  5148614 
 * Number of Pools  =  34 
 * Pool Names       :
 BR-Pal; KY10; KY11; KY12; KY13; KY14; KY15; KY16; KY17; KY18; KY19; KY1; KY20; KY2; KY3; KY4; KY5; KY6; KY7; KY8; KY9; AR-Gol; US-CAOx; US-Col; US-Nca; US-Sdi; US-Sok; US-Vir17-VA1; US-Vir17-VA2; US-Vir18-VA3; US-Vir18-VA4; US-Wat; US-Wis2; US-Wis
 * * * * * * * * * * * * * * 
```

![](figures/KY_analysis_github/fig03.png)

Figure 3: Random allele PCA of the 20 KY Pool-Seq and other North and South American *D. suzukii* samples.

### 2.1.2 Various differentiation statistics (American sample only)

Various statistics related to differentiation were computed as follows on the data set consisting of American samples:

``` r
auto.pooldata=readRDS("auto.pooldata.new.rds")
auto.pooldata.fstats=compute.fstats(auto.pooldata,nsnp.per.bjack.block = 25000,computeQmat = F)
```

    Block-Jackknife specification
    250 Jackknife blocks identified with 6250000 SNPs (out of 6299920 ).
     SNPs map to 4 different chrom/scaffolds
    Average (min-max) Block Sizes: 0.572 ( 0.329 - 6.295 ) Mb
    Estimating Q1
    Estimating Q2
    Estimating within-population heterozygosities
    Estimating F2, pairwise Fst (method=Identity), and pairwise divergence (1-Q2)
    Estimating F3 and F3* (n= 70278 configurations)
    Estimating F4 (n= 878475 configurations)

    Overall Analysis Time: 0 h 2 m 28 s

``` r
auto.pooldata.am=pooldata.subset(auto.pooldata,min.maf=0.005,
                                 pool.index = which(grepl("Amer",det.sample$continent) & auto.pooldata@poolnames!="US-Haw"))
```

    Data consists of 5148614 SNPs for 34 Pools

``` r
auto.pooldata.am.fst=computeFST(auto.pooldata.am,nsnp.per.bjack.block = 25000,sliding.window.size = 500)
```

    Computation of Fst (Hivert et al., 2018)
    Computing SNP-specific Q1 and Q2 (Anova estimator)
    Starting Block-Jackknife sampling
    203 Jackknife blocks identified with 5075000 SNPs (out of 5148614 ).
     SNPs map to 3 different chrom/scaffolds
    Average (min-max) Block Sizes: 0.693 ( 0.411 - 7.55 ) Mb
    Start sliding-window scan
    4 chromosomes scanned (with more than 500 SNPs)

    Average (min-max) Window Sizes 14.2 ( 3.8 - 613.9 ) kb

``` r
auto.pooldata.am.fst$Fst
```

        Estimate   bjack mean   bjack s.e.      CI95inf      CI95sup 
    0.0375702767 0.0375448390 0.0003119702 0.0369333774 0.0381563007 

``` r
auto.pooldata.am.fstats=compute.fstats(auto.pooldata.am,nsnp.per.bjack.block = 25000,computeQmat = F)
```

    Block-Jackknife specification
    203 Jackknife blocks identified with 5075000 SNPs (out of 5148614 ).
     SNPs map to 3 different chrom/scaffolds
    Average (min-max) Block Sizes: 0.693 ( 0.411 - 7.55 ) Mb
    Estimating Q1
    Estimating Q2
    Estimating within-population heterozygosities
    Estimating F2, pairwise Fst (method=Identity), and pairwise divergence (1-Q2)
    Estimating F3 and F3* (n= 17952 configurations)
    Estimating F4 (n= 139128 configurations)

    Overall Analysis Time: 0 h 0 m 50 s

``` r
rm(auto.pooldata,auto.pooldata.am)
```

#### 2.1.2.1 heterozygosities

![](figures/KY_analysis_github/fig04.png)

Figure 4: Estimated within-population heterozygosities with their 95% confidence intervals for the 20 KY Pool-Seq and other American *D. suzukii* samples.

Heterozygosities were similar across samples except for KY17 and KY11 that displayed somewhat lower values (less diversity due to higher relationship among sampled individual? or true lower $N_e$ due to seasonal variation in pop. size?)

#### 2.1.2.2 pairwise $F_{ST}$ and nucleotide divergence

![](figures/KY_analysis_github/fig05.png)

Figure 5: Heatmaps of the matrices of estimated pairwise-population absolute divergence (left) and $F_{ST}$ (right) for the 20 KY Pool-Seq and other American *D. suzukii* samples.

#### 2.1.2.3 $F_3$-based admixture test

![](figures/KY_analysis_github/fig06.png)

Figure 6: Lowest estimated f3 statistics with their 95% confidence intervals for the 20 KY samples (taken as target) with all other possible source populations.

Some significant signal of admixture is detected in KY13 ancestry.

#### 2.1.2.4 $F_{ST}$-scan (overlapping windows of 500 consecutive SNPs

![](figures/KY_analysis_github/fig07.png)

Figure 7: Manhattan plot of the multi-locus FST computed over sliding-windows of 500 SNPs. The colors indicate alternate autosomes (2L, 2R, 3 and 4)

#### 2.1.2.5 Hierarchical $F_{ST}$ focusing on KY samples

Hierarchical $F_{ST}$ were computed by defining group according to the locality (i.e., Berea of Lexington). By doing so, the within group differentiation ($F_{SG}$) may capture signal of differentiation across year/season. Note that almost no differentiation is observed between the two localities ($F_{GT}$ almost null).

```
Data consists of 4906966 SNPs for 20 Pools
```

```
Computation of hierarchical Fst (Gautier et al., 2024)
2 groups of pop samples declared in struct object:
    Berea Lexington 
        1         2 
Computing SNP-specific Q1, Q2 and Q3 (Anova estimator)
Starting Block-Jackknife sampling
193 Jackknife blocks identified with 4825000 SNPs (out of 4906966 ).
 SNPs map to 3 different chrom/scaffolds
Average (min-max) Block Sizes: 0.727 ( 0.432 - 7.623 ) Mb
Start sliding-window scan
4 chromosomes scanned (with more than 500 SNPs)

Average (min-max) Window Sizes 14.9 ( 4 - 640.5 ) kb
```

```
   Estimate  bjack mean  bjack s.e.     CI95inf     CI95sup 
0.038123954 0.038167902 0.000335098 0.037511110 0.038824694 
```

```
    Estimate   bjack mean   bjack s.e.      CI95inf      CI95sup 
0.0388292831 0.0388719853 0.0003420932 0.0382014826 0.0395424880 
```

```
    Estimate   bjack mean   bjack s.e.      CI95inf      CI95sup 
0.0003380015 0.0003460644 0.0001200895 0.0001106889 0.0005814399 
```

![](figures/KY_analysis_github/fig08.png)

Figure 8: Manhattan plot of the multi-locus $F_{SG}$ computed over sliding-windows of 500 SNPs across the KY populations (defining groups according to the locality). The colors indicate alternate autosomes (2L, 2R, 3 and 4)

## 2.2 X chromosome

### 2.2.1 PCA

As shown, no surprise also, KY samples are closely reated to other North-Eastern American samples!

#### 2.2.1.1 all samples

```
 * * * PoolData Object * * * 
 * Number of SNPs   =  1167654 
 * Number of Pools  =  53 
 * Pool Names       :
 BR-Pal; CN-Bei; CN-Lia; CN-Shi; DE-Dos; ES-Bar; FR-Cor; FR-Lez; FR-Par; FR-Run; IT-Tre; JP-Kan; JP-Sap2; JP-Sap; JP-Tok; KY10; KY11; KY12; KY13; KY14; KY15; KY16; KY17; KY18; KY19; KY1; KY20; KY2; KY3; KY4; KY5; KY6; KY7; KY8; KY9; AR-Gol; CH-Del; DE-Jen; RS-Zaj; PT-CP21; US-CAOx; US-Col; US-Haw; US-Nca; US-Sdi; US-Sok; US-Vir17-VA1; US-Vir17-VA2; US-Vir18-VA3; US-Vir18-VA4; US-Wat; US-Wis2; US-Wis
 * * * * * * * * * * * * * * 
```

![](figures/KY_analysis_github/fig09.png)

Figure 9: Random allele PCA of the 20 KY Pool-Seq and other worlwide *D. suzukii* samples for X chromosome.

#### 2.2.1.2 Only continental America

```
 * * * PoolData Object * * * 
 * Number of SNPs   =  906523 
 * Number of Pools  =  34 
 * Pool Names       :
 BR-Pal; KY10; KY11; KY12; KY13; KY14; KY15; KY16; KY17; KY18; KY19; KY1; KY20; KY2; KY3; KY4; KY5; KY6; KY7; KY8; KY9; AR-Gol; US-CAOx; US-Col; US-Nca; US-Sdi; US-Sok; US-Vir17-VA1; US-Vir17-VA2; US-Vir18-VA3; US-Vir18-VA4; US-Wat; US-Wis2; US-Wis
 * * * * * * * * * * * * * * 
```

![](figures/KY_analysis_github/fig10.png)

Figure 10: Random allele PCA of the 20 KY Pool-Seq and other North and South American *D. suzukii* samples for the X chromosome.

### 2.2.2 Various differentiation statistics (American sample only)

Various statistics related to differentiation were computed as follows on the data set consisting of American samples:

``` r
X.pooldata=readRDS("X.pooldata.new.rds")
X.pooldata.fstats=compute.fstats(X.pooldata,nsnp.per.bjack.block = 5000,computeQmat = F)
```

    Block-Jackknife specification
    233 Jackknife blocks identified with 1165000 SNPs (out of 1167654 ).
     SNPs map to different chrom/scaffolds
    Average (min-max) Block Sizes: 0.137 ( 0.071 - 0.887 ) Mb
    Estimating Q1
    Estimating Q2
    Estimating within-population heterozygosities
    Estimating F2, pairwise Fst (method=Identity), and pairwise divergence (1-Q2)
    Estimating F3 and F3* (n= 70278 configurations)
    Estimating F4 (n= 878475 configurations)

    Overall Analysis Time: 0 h 0 m 30 s

``` r
X.pooldata.am=pooldata.subset(X.pooldata,min.maf=0.005,
                                 pool.index = which(grepl("Amer",det.sample$continent) & X.pooldata@poolnames!="US-Haw"))
```

    Data consists of 906523 SNPs for 34 Pools

``` r
X.pooldata.am.fst=computeFST(X.pooldata.am,nsnp.per.bjack.block = 5000,sliding.window.size = 500)
```

    Computation of Fst (Hivert et al., 2018)
    Computing SNP-specific Q1 and Q2 (Anova estimator)
    Starting Block-Jackknife sampling
    181 Jackknife blocks identified with 905000 SNPs (out of 906523 ).
     SNPs map to different chrom/scaffolds
    Average (min-max) Block Sizes: 0.177 ( 0.086 - 1.042 ) Mb
    Start sliding-window scan
    1 chromosomes scanned (with more than 500 SNPs)

    Average (min-max) Window Sizes 17.8 ( 6 - 387.2 ) kb

``` r
X.pooldata.am.fst$Fst
```

        Estimate   bjack mean   bjack s.e.      CI95inf      CI95sup 
    0.0492314174 0.0492405175 0.0004591834 0.0483405181 0.0501405169 

``` r
X.pooldata.am.fstats=compute.fstats(X.pooldata.am,nsnp.per.bjack.block = 5000,computeQmat = F)
```

    Block-Jackknife specification
    181 Jackknife blocks identified with 905000 SNPs (out of 906523 ).
     SNPs map to different chrom/scaffolds
    Average (min-max) Block Sizes: 0.177 ( 0.086 - 1.042 ) Mb
    Estimating Q1
    Estimating Q2
    Estimating within-population heterozygosities
    Estimating F2, pairwise Fst (method=Identity), and pairwise divergence (1-Q2)
    Estimating F3 and F3* (n= 17952 configurations)
    Estimating F4 (n= 139128 configurations)

    Overall Analysis Time: 0 h 0 m 10 s

``` r
rm(X.pooldata,X.pooldata.am)
```

#### 2.2.2.1 heterozygosities

![](figures/KY_analysis_github/fig11.png)

Figure 11: Estimated within-population heterozygosities with their 95% confidence intervals for the 20 KY Pool-Seq and other American *D. suzukii* samples for the X chromosome.

Heterozygosities were similar across samples except for KY17 and KY11 that displayed somewhat lower values (less diversity due to higher relationship among sampled individual? or true lower $N_e$ due to seasonal variation in pop. size?)

#### 2.2.2.2 pairwise $F_{ST}$ and nucleotide divergence

![](figures/KY_analysis_github/fig12.png)

Figure 12: Heatmaps of the matrices of estimated pairwise-population absolute divergence (left) and $F_{ST}$ (right) for the 20 KY Pool-Seq and other American *D. suzukii* samples for the X chromosome.

#### 2.2.2.3 $F_{ST}$-scan (overlapping windows of 500 consecutive SNPs

![](figures/KY_analysis_github/fig13.png)

Figure 13: Manhattan plot of the multi-locus FST computed over sliding-windows of 500 SNPs for the X chromosome.

#### 2.2.2.4 Hierarchical $F_{ST}$ focusing on KY samples

Hierarchical $F_{ST}$ were computed by defining group according to the locality (i.e., Berea of Lexington). By doing so, the within group differentiation ($F_{SG}$) may capture signal of differentiation across year/season. Note that almost no differentiation is observed between the two localities ($F_{GT}$ almost null).

```
Data consists of 843615 SNPs for 20 Pools
```

```
Computation of hierarchical Fst (Gautier et al., 2024)
2 groups of pop samples declared in struct object:
    Berea Lexington 
        1         2 
Computing SNP-specific Q1, Q2 and Q3 (Anova estimator)
Starting Block-Jackknife sampling
33 Jackknife blocks identified with 825000 SNPs (out of 843615 ).
 SNPs map to different chrom/scaffolds
Average (min-max) Block Sizes: 0.899 ( 0.646 - 3.041 ) Mb
Start sliding-window scan
1 chromosomes scanned (with more than 500 SNPs)

Average (min-max) Window Sizes 19.1 ( 6.3 - 397.2 ) kb
```

```
   Estimate  bjack mean  bjack s.e.     CI95inf     CI95sup 
0.044874261 0.045123219 0.001073023 0.043020094 0.047226344 
```

```
  Estimate bjack mean bjack s.e.    CI95inf    CI95sup 
0.04723712 0.04747917 0.00111307 0.04529755 0.04966078 
```

```
     Estimate    bjack mean    bjack s.e.       CI95inf       CI95sup 
-0.0016014876 -0.0015907746  0.0002889523 -0.0021571210 -0.0010244281 
```

![](figures/KY_analysis_github/fig14.png)

Figure 14: Manhattan plot of the multi-locus $F_{SG}$ computed over sliding-windows of 500 SNPs across the KY populations (defining groups according to the locality) for the X chromosome

# 3 BayPass analyses

## 3.1 Preparing files and running BayPass

Two different set of files were prepared for the analyses of *CTmin* (20 phenotyped samples) and *Hkd* (Heat know-down 18 phenotyped samples) data. The KY20 sample was excluded from the analyses as the underling strain was maintained for 4 generations in the lab. For the *CTmin* data set, in addition to *CTmin*, the *PropT32_07* (proportion of days with a maximal temperature \>32°C, up to seven days prior collection date) and *PrecMean1530* (Mean precipation from 15 to 30 days prior collection date) environmental variables were also analyzed. In addition, a (rough) *C2* contrast analysis contrasting early (i.e. collection data in July or August) and late summer/autumn (collection data in September to November) was also carried out.

``` r
ky.pheno=read.table("ky.pheno.env",h=T,sep="\t",dec=",",row.names=1)
ky.ct.sel=rownames(ky.pheno)[!is.na(ky.pheno$CTmin)]
ky.ct.sel=ky.ct.sel[ky.ct.sel!="KY20"]
ky.hkd.sel=rownames(ky.pheno)[!is.na(ky.pheno$Hkd)]
ky.hkd.sel=ky.hkd.sel[ky.hkd.sel!="KY20"]

X.pooldata=readRDS("X.pooldata.new.rds")
X.pooldata.ky.ct=pooldata.subset(X.pooldata,min.maf=0.01,pool.index = which(det.sample$Id%in%ky.ct.sel))
```

    Data consists of 815578 SNPs for 19 Pools

``` r
pooldata2genobaypass(X.pooldata.ky.ct,prefix = "baypass_files/X.ky.new.ct")
write.table(t(ky.pheno[X.pooldata.ky.ct@poolnames,]$CTmin),file="baypass_files/ky.ct.new.pheno",quote=F,row.names = F,col.names=F)
write.table(t(ky.pheno[X.pooldata.ky.ct@poolnames,]$CTmin_sd),file="baypass_files/ky.ct.new.pheno.sd",quote=F,row.names = F,col.names=F)
write.table(t(ky.pheno[X.pooldata.ky.ct@poolnames,c("CTmin","PropT32_07","PrecMean1530")]),
            file="baypass_files/ky.ct.new.pheno.env",quote=F,row.names = F,col.names=F)
write.table(t(ky.pheno[X.pooldata.ky.ct@poolnames,c("Season")]),
            file="baypass_files/ky.ct.new.contrast",quote=F,row.names = F,col.names=F)
rm(X.pooldata.ky.ct)

X.pooldata.ky.hkd=pooldata.subset(X.pooldata,min.maf=0.01,pool.index = which(det.sample$Id%in%ky.hkd.sel))
```

    Data consists of 815099 SNPs for 17 Pools

``` r
pooldata2genobaypass(X.pooldata.ky.hkd,prefix = "baypass_files/X.ky.new.hkd")
write.table(t(ky.pheno[X.pooldata.ky.hkd@poolnames,]$Hkd),file="baypass_files/ky.hkd.new.pheno",quote=F,row.names = F,col.names=F)
write.table(t(ky.pheno[X.pooldata.ky.hkd@poolnames,]$Hkd_sd),file="baypass_files/ky.hkd.new.pheno.sd",quote=F,row.names = F,col.names=F)
rm(X.pooldata.ky.hkd,X.pooldata)

A.pooldata=readRDS("auto.pooldata.new.rds")
A.pooldata.ky.ct=pooldata.subset(A.pooldata,min.maf=0.01,pool.index = which(det.sample$Id%in%ky.ct.sel))
```

    Data consists of 4746028 SNPs for 19 Pools

``` r
pooldata2genobaypass(A.pooldata.ky.ct,prefix = "baypass_files/A.ky.new.ct")
rm(A.pooldata.ky.ct)

A.pooldata.ky.hkd=pooldata.subset(A.pooldata,min.maf=0.01,pool.index = which(det.sample$Id%in%ky.hkd.sel))
```

    Data consists of 4746498 SNPs for 17 Pools

``` r
pooldata2genobaypass(A.pooldata.ky.hkd,prefix = "baypass_files/A.ky.new.hkd")
rm(A.pooldata.ky.hkd,A.pooldata)
```

BayPass was then run using these commands:

``` bash
ifx_baypass -pooldatafile A.ky.new.ct.genobaypass -poolsizefile A.ky.new.ct.poolsize -efile ky.ct.new.pheno.env -contrastfile ky.ct.new.contrast -outprefix A_ct_new -nthreads 8
i_baypass -pooldatafile A.ky.new.hkd.genobaypass -poolsizefile A.ky.new.hkd.poolsize -efile ky.hkd.new.pheno -outprefix A_hkd_new -nthreads 8
ifx_baypass -pooldatafile X.ky.new.ct.genobaypass -poolsizefile X.ky.new.ct.poolsize -efile ky.ct.new.pheno.env -contrastfile ky.ct.new.contrast -outprefix X_ct_new -nthreads 4
i_baypass -pooldatafile X.ky.new.hkd.genobaypass -poolsizefile X.ky.new.hkd.poolsize -efile ky.hkd.new.pheno -outprefix X_hkd_new -nthreads 4
```

## 3.2 *CTmin* data set

### 3.2.1 $\Omega$ matrices

![](figures/KY_analysis_github/fig15.png)

Figure 15: Estimated Omega for Autosome and X

![](figures/KY_analysis_github/fig16.png)

Figure 16: Estimated Omega for Autosome and X

### 3.2.2 Differentiation scan

```
5561606  SNPs found in  5  different chromosomes
1674226  SNPs retained mapping to 5  different chromosomes
Mean Score value: -1.47764 
```

![](figures/KY_analysis_github/fig17.png)

Figure 17: Whole-Genome scan for Adaptive differentiation on the CTmin dataset

![](figures/KY_analysis_github/fig18.png)

Figure 18: Whole-Genome scan for Adaptive differentiation on the CTmin dataset

With $\xi=2$, 358 significant windows are identified with the following characteristics:

    Distribution of Window Size in kb

        Min.  1st Qu.   Median     Mean  3rd Qu.     Max. 
      0.1060   0.3895   0.7105   4.5352   1.2977 496.0400 

    Distribution of Window number of SNPs

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       7.00   10.25   14.00   17.85   18.75  446.00 

    Top ten windows

|     | chr   |      beg |      end |   size | nsnps | Lindley score peak value | -log10(p-val) peak pos | -log10(p-val) peak value |
|:----|:------|---------:|---------:|-------:|------:|-------------------------:|:-----------------------|:-------------------------|
| 159 | chr3  | 53880372 | 54376412 | 496040 |   446 |                462.00228 | 53881590               | 17.218915747             |
| 322 | chrX  | 26882923 | 26967925 |  85002 |   187 |                197.06614 | 26883643               | 11.5176642               |
| 1   | chr2L | 25669892 | 26074752 | 404860 |    96 |                 76.90364 | 26015742               | 12.35799267              |
| 323 | chrX  | 27373889 | 27483349 | 109460 |    61 |                 54.05460 | 27374125               | 10.53847206              |
| 95  | chr2R |  1034583 |  1052286 |  17703 |    41 |                 48.00487 | 1034814                | 9.55907781               |
| 96  | chr2R | 14373115 | 14375075 |   1960 |    45 |                 46.14472 | 14373232               | 10.14299868              |
| 160 | chr3  | 86816956 | 86818424 |   1468 |    32 |                 45.65675 | 86816969               | 17.218915747             |
| 161 | chr3  | 63473266 | 63475647 |   2381 |    58 |                 37.62427 | 63474080               | 9.75911134               |
| 162 | chr3  | 10664257 | 10719711 |  55454 |    72 |                 37.31620 | 10664262               | 11.15743307              |
| 163 | chr3  | 65201051 | 65206700 |   5649 |    36 |                 37.31062 | 65201243               | 8.00726847               |

### 3.2.3 Seasonal contrast analysis

```
5561606  SNPs found in  5  different chromosomes
1674226  SNPs retained mapping to 5  different chromosomes
Mean Score value: -1.532668 
```

![](figures/KY_analysis_github/fig19.png)

Figure 19: Whole-Genome scan for the season contrast

![](figures/KY_analysis_github/fig20.png)

Figure 20: Whole-Genome scan for the season contrast

With $\xi=2$, 65 significant windows are identified with the following characteristics:

    Distribution of Window Size in kb

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
      0.087   0.552   0.889   2.982   1.687  66.649 

    Distribution of Window number of SNPs

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       9.00   14.00   17.00   19.97   22.00   79.00 

    Top ten windows

|     | chr  |      beg |      end |  size | nsnps | Lindley score peak value | -log10(p-val) peak pos | -log10(p-val) peak value |
|:----|:-----|---------:|---------:|------:|------:|-------------------------:|:-----------------------|:-------------------------|
| 25  | chr3 | 53887271 | 53953920 | 66649 |    79 |                 66.58117 | 53887478               | 5.48339291               |
| 45  | chrX | 26882923 | 26896755 | 13832 |    65 |                 35.65513 | 26883399               | 4.56791271               |
| 46  | chrX |  3456493 |  3459747 |  3254 |    31 |                 19.47483 | 3456673                | 4.72407237               |
| 26  | chr3 | 62396246 | 62398082 |  1836 |    38 |                 18.82707 | 62396733               | 5.22698271               |
| 27  | chr3 | 68213360 | 68214687 |  1327 |    29 |                 17.04426 | 68213528               | 4.18762665               |
| 47  | chrX | 10749657 | 10750636 |   979 |    22 |                 14.95122 | 10749730               | 6.58271441               |
| 28  | chr3 | 53880372 | 53885962 |  5590 |    20 |                 14.41679 | 53881590               | 4.53582969               |
| 29  | chr3 | 62678726 | 62679969 |  1243 |    27 |                 14.00093 | 62678901               | 4.66907995               |
| 48  | chrX | 16565928 | 16566954 |  1026 |    31 |                 13.63407 | 16566063               | 4.22761739               |
| 30  | chr3 | 63234526 | 63236612 |  2086 |    29 |                 13.12996 | 63234895               | 5.29028442               |

### 3.2.4 GWAS

```
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-23.010 -12.524 -10.999 -10.690  -9.471  41.349 
```

```
5561606  SNPs found in  5  different chromosomes
1674226  SNPs retained mapping to 5  different chromosomes
Mean Score value: -0.5666882 
```

![](figures/KY_analysis_github/fig21.png)

Figure 21: Whole-Genome scan for Association with CTmin

No significant windows (even at $\xi=1$)

### 3.2.5 GEA

#### 3.2.5.1 PropT32_07 covariable

```
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-23.001 -11.554 -10.006  -9.497  -8.331  56.746 
```

```
5561606  SNPs found in  5  different chromosomes
1674226  SNPs retained mapping to 5  different chromosomes
Mean Score value: -0.5674109 
```

![](figures/KY_analysis_github/fig22.png)

Figure 22: Whole-Genome scan for Association with PropT32_07

With $\xi=1$, 0 significant windows are identified with the following characteristics:

    Distribution of Window Size in kb

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
                                                    

    Distribution of Window number of SNPs

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
                                                    

    Top ten windows

| chr | beg | end | size | nsnps | Lindley score peak value | BF (dB) peak pos | BF (dB) peak value |
|-----|-----|-----|------|-------|--------------------------|------------------|--------------------|

#### 3.2.5.2 PrecMean1530 covariable

```
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-23.005 -11.625 -10.077  -9.609  -8.445  53.456 
```

```
5561606  SNPs found in  5  different chromosomes
1674226  SNPs retained mapping to 5  different chromosomes
Mean Score value: -0.5680702 
```

![](figures/KY_analysis_github/fig23.png)

Figure 23: Whole-Genome scan for Association with PrecMean1530

With $\xi=1$, no significant windows are identified

## 3.3 *Hkd* data set

``` r
#autosomes
hkd.om.A    = as.matrix(read.table(gzfile(paste0(wd,"/ana_baypass_new/A_hkd_new_mat_omega.out.gz"))))
colnames(hkd.om.A)=rownames(hkd.om.A)=ky.hkd.sel
hkd.pixtx.A = fread(paste0(wd,"/ana_baypass_new/A_hkd_new_summary_pi_xtx.out.gz"),data.table=F,h=T)
hkd.beta.A  = fread(paste0(wd,"/ana_baypass_new/A_hkd_new_summary_betai_reg.out.gz"),data.table=F,h=T)
#X
hkd.om.X    = as.matrix(read.table(gzfile(paste0(wd,"/ana_baypass_new/X_hkd_new_mat_omega.out.gz"))))
colnames(hkd.om.X)=rownames(hkd.om.X)=ky.hkd.sel
hkd.pixtx.X = fread(paste0(wd,"/ana_baypass_new/X_hkd_new_summary_pi_xtx.out.gz"),data.table=F,h=T)
hkd.beta.X  = fread(paste0(wd,"/ana_baypass_new/X_hkd_new_summary_betai_reg.out.gz"),data.table=F,h=T)
```

### 3.3.1 $\Omega$ matrices

![](figures/KY_analysis_github/fig24.png)

Figure 24: Estimated Omega for Autosome and X

![](figures/KY_analysis_github/fig25.png)

Figure 25: Estimated Omega for Autosome and X

### 3.3.2 Differentiation scan

```
5561597  SNPs found in  5  different chromosomes
WARNING: 15  values are Inf in the pvalue vector: there were set to the maximum finite value
1676754  SNPs retained mapping to 5  different chromosomes
Mean Score value: -1.482322 
```

![](figures/KY_analysis_github/fig26.png)

Figure 26: Whole-Genome scan for Adaptative differentiation on the CTmin dataset

![](figures/KY_analysis_github/fig27.png)

Figure 27: Whole-Genome scan for Adaptative differentiation on the CTmin dataset

With $\xi=2$, significant windows are identified with the following characteristics:

    Distribution of WIndow Size in kb

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
      0.093   0.372   0.699   4.924   1.287 500.312 

    Distribution of WIndow number of SNPs

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       6.00   10.00   14.00   17.81   19.00  447.00 

    Top ten windows

|     | chr   |      beg |      end |   size | nsnps | Lindley score peak value | -log10(p-val) peak pos | -log10(p-val) peak value |
|:----|:------|---------:|---------:|-------:|------:|-------------------------:|:-----------------------|:-------------------------|
| 143 | chr3  | 53880372 | 54380684 | 500312 |   447 |                459.58289 | 53881590               | 15.65355977              |
| 305 | chrX  | 26882923 | 26964284 |  81361 |   184 |                199.26060 | 26883643               | 11.85401247              |
| 1   | chr2L | 25669892 | 26088810 | 418918 |   108 |                 89.48751 | 26015742               | 13.29183194              |
| 306 | chrX  | 27373889 | 27482857 | 108968 |    59 |                 52.50411 | 27374125               | 10.64879144              |
| 89  | chr2R |  1034583 |  1052752 |  18169 |    42 |                 48.56139 | 1034814                | 9.67169996               |
| 144 | chr3  | 10664257 | 10721597 |  57340 |    82 |                 41.71015 | 10664262               | 11.09355745              |
| 145 | chr3  | 86816956 | 86818319 |   1363 |    29 |                 40.96068 | 86816969               | 15.65355977              |
| 146 | chr3  | 65201051 | 65206782 |   5731 |    36 |                 37.50870 | 65201243               | 8.70174407               |
| 147 | chr3  |  2382640 |  2395104 |  12464 |    31 |                 36.19221 | 2383254                | 10.32820834              |
| 148 | chr3  | 63473266 | 63475605 |   2339 |    54 |                 34.95429 | 63474080               | 9.3197791                |

As expected similar windows than for *CTmin* data set show up (almost same sample and overall differentiation statistic).

### 3.3.3 GWAS

```
   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
-22.840 -10.219  -8.761  -8.211  -7.100  50.612 
```

```
5561597  SNPs found in  5  different chromosomes
1676754  SNPs retained mapping to 5  different chromosomes
Mean Score value: -0.5684352 
```

![](figures/KY_analysis_github/fig28.png)

Figure 28: Whole-Genome scan for Asoociation with Hkd

Only one (spurious) significant window at $\xi=1$ (see BF peak value which is not conclusive):

| chr   |     beg |     end | size | nsnps | Lindley score peak pos. | Lindley score peak value | BF (dB) peak pos | BF (dB) peak value |
|:------|--------:|--------:|-----:|------:|------------------------:|-------------------------:|:-----------------|:-------------------|
| chr2L | 6103225 | 6105644 | 2419 |    29 |                 6103449 |                 8.836231 | 6105644          | 3.51663963         |

# 4 References

CAMUS L., RODE N. O., SERGA S., LOISEAU A., CHEN X., IAMPIETRO C., KENIS M., MARANDE W., MENSCH J., PARRINELLO H., SAVIĆ VESELINOVIĆ M., VALIÈRE S., ZHANG J., ESTOUP A., BOITARD S., GAUTIER M., 2024 [New insights into past and future invasion of drosophila suzukii using novel genomic resources and statistical methods to combine individual and pool sequencing data](https://doi.org/10.1101/2024.10.11.617812). bioRxiv: 10.1101/2024.10.11.617812.

CHEN S., ZHOU Y., CHEN Y., GU J., 2018 [Fastp: An ultra-fast all-in-one FASTQ preprocessor.](https://doi.org/10.1093/bioinformatics/bty560) Bioinformatics **34**: i884–i890.

DANECEK P., BONFIELD J. K., LIDDLE J., MARSHALL J., OHAN V., POLLARD M. O., WHITWHAM A., KEANE T., MCCARTHY S. A., DAVIES R. M., LI H., 2021 [Twelve years of SAMtools and BCFtools](https://doi.org/10.1093/gigascience/giab008). GigaScience **10**: giab008.

FENG S., DEGREY S. P., GUÉDOT C., SCHOVILLE S. D., POOL J. E., 2024 [Genomic Diversity Illuminates the Environmental Adaptation of Drosophila suzukii](https://doi.org/10.1093/gbe/evae195). Genome Biology and Evolution **16**: evae195.

GARRISON E., MARTH G., 2012 [Haplotype-based variant detection from short-read sequencing](https://doi.org/10.48550/ARXIV.1207.3907). arXiv **1207.3907**.

LI H., HANDSAKER B., WYSOKER A., FENNELL T., RUAN J., HOMER N., MARTH G., ABECASIS G., DURBIN R., 2009 [The sequence alignment/map format and SAMtools.](https://doi.org/10.1093/bioinformatics/btp352) Bioinformatics **25**: 2078–9.

OLAZCUAGA L., LOISEAU A., PARRINELLO H., PARIS M., FRAIMOUT A., GUEDOT C., DIEPENBROCK L. M., KENIS M., ZHANG J., CHEN X., BOROWIEC N., FACON B., VOGT H., PRICE D. K., VOGEL H., PRUD’HOMME B., ESTOUP A., GAUTIER M., 2020 [A Whole-Genome Scan for Association with Invasion Success in the Fruit Fly Drosophila suzukii Using Contrasts of Allele Frequencies Corrected for Population Structure](https://doi.org/10.1093/molbev/msaa098). Molecular Biology and Evolution **37**: 2369–2385.

PEDERSEN B. S., QUINLAN A. R., 2017 [Mosdepth: quick coverage calculation for genomes and exomes](https://doi.org/10.1093/bioinformatics/btx699). Bioinformatics **34**: 867–868.

SARIO S., MARQUES J. P., FARELO L., AFONSO S., SANTOS C., MELO-FERREIRA J., 2024 [Dissecting the invasion history of spotted-wing drosophila (drosophila suzukii) in portugal using genomic data](https://doi.org/10.1186/s12864-024-10739-8). BMC Genomics **25**: 813.

TURELLI M., COOPER B. S., RICHARDSON K. M., GINSBERG P. S., PECKENPAUGH B., ANTELOPE C. X., KIM K. J., MAY M. R., ABRIEUX A., WILSON D. A., BRONSKI M. J., MOORE B. R., GAO J.-J., EISEN M. B., CHIU J. C., CONNER W. R., HOFFMANN A. A., 2018 [Rapid global spread of wRi-like wolbachia across multiple drosophila](https://doi.org/10.1016/j.cub.2018.02.015). Current Biology **28**: 963–971.e8.

VASIMUDDIN Md., MISRA S., LI H., ALURU S., 2019 [Efficient architecture-aware acceleration of BWA-MEM for multicore systems](https://doi.org/10.1109/IPDPS.2019.00041). In: *2019 IEEE international parallel and distributed processing symposium (IPDPS)*, pp. 314–324.
