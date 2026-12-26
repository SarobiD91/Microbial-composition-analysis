# Microbial composition analysis from an OTU table
#
# Makes stacked bar plots, percentage tables and group comparisons at
# phylum and genus level.
#
# Input
#   otu_table.csv   first column OTU, one column per sample
#                   (relative abundance or rarefied counts)
#   taxonomy.csv    columns OTU, Phylum and Genus
#   metadata.csv    columns sample_id, Treatment and DAT (sampling time)
#
# Output (in the results folder)
#   barplot_*.png       stacked bar plots
#   percentage_*.csv    percentage of each taxon per group
#   mann_whitney_*.csv  Mann-Whitney U tests between groups for each taxon
#
# Packages: install.packages(c("dplyr", "tidyr", "ggplot2", "viridis"))

library(dplyr)
library(tidyr)
library(ggplot2)
library(viridis)

## 1. Settings ---------------------------------------------------------------

otu_file      <- "otu_table.csv"
taxonomy_file <- "taxonomy.csv"
metadata_file <- "metadata.csv"
output_dir    <- "results"

group_var <- "Treatment"   # metadata column with the groups to compare
time_var  <- "DAT"         # metadata column with the sampling time

## 2. Load and combine the data ----------------------------------------------

otu_table <- read.csv(otu_file, check.names = FALSE)
taxonomy  <- read.csv(taxonomy_file)
metadata  <- read.csv(metadata_file)

dat <- otu_table %>%
  pivot_longer(-OTU, names_to = "sample_id", values_to = "Abundance") %>%
  left_join(taxonomy, by = "OTU") %>%
  inner_join(metadata, by = "sample_id") %>%
  mutate(across(c(Phylum, Genus),
                ~ ifelse(is.na(.x) | .x == "", "Unclassified", .x)))

if (nrow(dat) == 0) {
  stop("No sample_id in the metadata matches a column name in the OTU table.")
}

dir.create(output_dir, showWarnings = FALSE)

## 3. Stacked bar plots ------------------------------------------------------

# Custom palette, replaced by viridis when there are more taxa than colors
palette <- c("#008000", "#708090", "#DB7093", "#9370DB", "#DC143C", "#FFFF00",
             "#808000", "#A0522D", "#4169E1", "#FF8C00", "#C0C0C0", "#FFC0CB",
             "#8B0000", "#FFD700", "#6B8E23", "#00FF00", "#2F4F4F", "#E0FFFF",
             "#6495ED", "#191970", "#8A2BE2", "#8B008B", "#BA55D3", "#D8BFD8",
             "#EE82EE", "#C71585", "#0000FF", "#7FFFD4", "#F5DEB3", "#FF1493",
             "#D2691E", "#D2B48C", "#008080", "#F0E68C", "#E6E6FA", "#FFA500",
             "#000000", "#FF00FF", "#A52A2A", "#FF4500", "#ADFF2F", "#8FBC8F",
             "#87CEFA", "#BC8F8F")

plot_composition <- function(rank, facet, title, legend = TRUE) {
  n_taxa <- n_distinct(dat[[rank]])
  colors <- if (n_taxa <= length(palette)) palette else viridis(n_taxa, option = "C")

  # Add up the OTUs of each taxon in each sample
  plot_data <- dat %>%
    group_by(sample_id, across(all_of(c(facet, rank)))) %>%
    summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop")

  p <- ggplot(plot_data, aes(x = sample_id, y = Abundance, fill = .data[[rank]])) +
    geom_col(position = "fill") +
    scale_fill_manual(values = colors) +
    facet_wrap(vars(.data[[facet]]), scales = "free_x") +
    labs(title = title, x = "Sample", y = "Relative abundance", fill = rank) +
    theme_minimal() +
    theme(
      axis.text.x     = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
      strip.text      = element_text(face = "bold"),
      legend.position = if (legend) "bottom" else "none",
      legend.text     = element_text(size = 7),
      legend.key.size = unit(0.3, "cm")
    )

  print(p)
  ggsave(file.path(output_dir, paste0("barplot_", rank, "_", facet, ".png")),
         p, width = 11, height = 7, dpi = 300, bg = "white")
}

plot_composition("Phylum", group_var, "Phylum composition by treatment")
plot_composition("Phylum", time_var, "Phylum composition over time")
# The genus legend is hidden because there are usually too many genera to show
plot_composition("Genus", group_var, "Genus composition by treatment", legend = FALSE)

## 4. Percentage tables ------------------------------------------------------

# Percentage of each taxon within each group or time point
percentage_table <- function(rank, group) {
  result <- dat %>%
    group_by(across(all_of(c(group, rank)))) %>%
    summarise(TotalAbundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
    group_by(across(all_of(group))) %>%
    mutate(Percentage = round(TotalAbundance / sum(TotalAbundance) * 100, 2)) %>%
    ungroup()

  write.csv(result, row.names = FALSE,
            file.path(output_dir, paste0("percentage_", rank, "_", group, ".csv")))
  result
}

phylum_by_group <- percentage_table("Phylum", group_var)
genus_by_group  <- percentage_table("Genus", group_var)
phylum_by_time  <- percentage_table("Phylum", time_var)
genus_by_time   <- percentage_table("Genus", time_var)

print(phylum_by_group)

## 5. Mann-Whitney U tests ---------------------------------------------------

# Compares the relative abundance of each taxon between every pair of groups.
# Each sample is one observation. P-values are adjusted with the
# Benjamini-Hochberg method.
compare_groups <- function(rank, group) {
  sample_values <- dat %>%
    group_by(sample_id, across(all_of(c(group, rank)))) %>%
    summarise(Abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
    group_by(sample_id) %>%
    mutate(Percentage = Abundance / sum(Abundance) * 100) %>%
    ungroup()

  pairs   <- combn(sort(unique(sample_values[[group]])), 2, simplify = FALSE)
  results <- list()

  for (taxon in unique(sample_values[[rank]])) {
    taxon_data <- sample_values[sample_values[[rank]] == taxon, ]
    for (pair in pairs) {
      x <- taxon_data$Percentage[taxon_data[[group]] == pair[1]]
      y <- taxon_data$Percentage[taxon_data[[group]] == pair[2]]
      results[[length(results) + 1]] <- data.frame(
        Taxon   = taxon,
        Group_1 = pair[1],
        Group_2 = pair[2],
        Mean_1  = mean(x),
        Mean_2  = mean(y),
        # Warnings about tied values are expected and hidden
        P_value = suppressWarnings(wilcox.test(x, y)$p.value)
      )
    }
  }

  results <- bind_rows(results) %>%
    mutate(P_adjusted = p.adjust(P_value, method = "BH")) %>%
    arrange(P_value)

  write.csv(results, row.names = FALSE,
            file.path(output_dir, paste0("mann_whitney_", rank, "_", group, ".csv")))
  results
}

phylum_tests <- compare_groups("Phylum", group_var)
genus_tests  <- compare_groups("Genus", group_var)

print(head(phylum_tests))
