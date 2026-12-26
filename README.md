# Microbial Composition Analysis

R script for analyzing microbial community composition from an OTU table. Produces stacked bar plots, percentage tables and group comparisons at phylum and genus level.

## Features

- Stacked bar plots of relative abundance by treatment and sampling time
- Percentage of each phylum and genus per group and time point
- Mann-Whitney U test for each taxon between every pair of groups
- Benjamini-Hochberg adjusted p-values
- Figures saved as PNG and tables as CSV

## Requirements

- R
- dplyr
- tidyr
- ggplot2
- viridis

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "viridis"))
```

## Input

Three CSV files in the working directory.

`otu_table.csv`: relative abundance or rarefied counts, OTUs in rows and samples in columns

| OTU | S1 | S2 | S3 |
|---|---|---|---|
| OTU1 | 120 | 98 | 143 |
| OTU2 | 15 | 22 | 9 |

`taxonomy.csv`: taxonomy of each OTU

| OTU | Phylum | Genus |
|---|---|---|
| OTU1 | Proteobacteria | Pseudomonas |
| OTU2 | Firmicutes | Bacillus |

`metadata.csv`: one row per sample

| sample_id | Treatment | DAT |
|---|---|---|
| S1 | Control | Day 00 |
| S2 | Control | Day 03 |
| S3 | Treated | Day 00 |

`DAT` is the sampling time.

## Usage

```r
source("microbial_composition.R")
```

Settings are at the top of the script.

| Setting | Default | Description |
|---|---|---|
| `otu_file` | `otu_table.csv` | OTU table |
| `taxonomy_file` | `taxonomy.csv` | Taxonomy table |
| `metadata_file` | `metadata.csv` | Sample metadata |
| `output_dir` | `results` | Output folder |
| `group_var` | `Treatment` | Metadata column with the groups to compare |
| `time_var` | `DAT` | Metadata column with the sampling time |

## Output

| File | Description |
|---|---|
| `barplot_Phylum_Treatment.png` | Phylum composition by treatment |
| `barplot_Phylum_DAT.png` | Phylum composition over time |
| `barplot_Genus_Treatment.png` | Genus composition by treatment |
| `percentage_*.csv` | Percentage of each phylum or genus per treatment or time point |
| `mann_whitney_*.csv` | Test results for each phylum or genus between treatments |

## Notes

- OTUs with no phylum or genus are labeled "Unclassified".
- The legend is hidden in the genus plot because of the large number of genera.
- Each sample is treated as an independent observation in the tests. Samples from different time points are pooled within each group.

## Author

Sarobi Das
