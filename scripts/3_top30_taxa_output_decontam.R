#!/usr/bin/env Rscript
#
# Multi-Output Taxonomic Analysis for V3-V4 16S Amplicon Data
# HORIZONTAL BAR CHARTS for easier comparison across samples
# Generates individual sample plots, condition-grouped plots, and comparisons
#

library(tidyverse)
library(ggplot2)
library(RColorBrewer)

# Optional package for high-contrast categorical colours
HAS_PALS <- requireNamespace("pals", quietly = TRUE)

if (!HAS_PALS) {
  cat("ℹ Package 'pals' not found. Attempting to install it...\n")
  tryCatch({
    install.packages("pals", repos = "https://cloud.r-project.org")
  }, error = function(e) {
    cat("⚠ Could not install 'pals':", conditionMessage(e), "\n")
  })
  HAS_PALS <- requireNamespace("pals", quietly = TRUE)
}

if (HAS_PALS) {
  cat("✓ Using 'pals' Glasbey palette for high-contrast taxa colours\n\n")
} else {
  cat("⚠ 'pals' unavailable. Falling back to RColorBrewer palette\n\n")
}

# Configuration
SPECIES_CONFIDENCE_THRESHOLD <- 0.95
GENUS_CONFIDENCE_THRESHOLD <- 0.80
SAMPLES_PER_PAGE <- 12  # For multi-panel overview plots
TOP_N <- 30 # Number of top taxa to display (capped at genus level)

# Parse command line arguments for metadata file
args <- commandArgs(trailingOnly = TRUE)
metadata_file <- if (length(args) > 0) args[1] else NULL

cat("========================================================================\n")
cat("Multi-Output Taxonomic Analysis (HORIZONTAL BARS - Publication-Ready)\n")
cat("========================================================================\n\n")

# ============================================================================
# FILE PATH CONFIGURATION
# ============================================================================
HARDCODED_METADATA <- "data/metadata_corrected.tsv"
HARDCODED_ABUNDANCE <- "ampliseq_filtered_prevalence_t0.5.decontam.no_blanks.tsv"
HARDCODED_TAXONOMY_DIR <- "results/dada2"
HARDCODED_TAXONOMY_FILE <- "results/dada2/ASV_tax_species.silva.tsv"

# ============================================================================
# AUTOMATIC PATH RESOLUTION
# ============================================================================

if (is.null(metadata_file) && !is.null(HARDCODED_METADATA)) {
  metadata_file <- HARDCODED_METADATA
}

abundance_file <- HARDCODED_ABUNDANCE

find_taxonomy_files <- function(search_dir = HARDCODED_TAXONOMY_DIR) {
  if (exists("HARDCODED_TAXONOMY_FILE") && !is.null(HARDCODED_TAXONOMY_FILE)) {
    if (file.exists(HARDCODED_TAXONOMY_FILE)) {
      return(HARDCODED_TAXONOMY_FILE)
    }
  }
  
  possible_patterns <- c(
    file.path(search_dir, "ASV_tax_species.gtdb*.tsv"),
    file.path(search_dir, "ASV_tax_species.silva*.tsv"),
    file.path(search_dir, "ASV_tax_species*.tsv"),
    file.path(search_dir, "ASV_tax*.tsv")
  )
  
  for (pattern in possible_patterns) {
    files <- Sys.glob(pattern)
    if (length(files) > 0) {
      return(files[1])
    }
  }
  return(NULL)
}

taxonomy_file <- find_taxonomy_files()

# ============================================================================
# FILE VALIDATION
# ============================================================================

if (!file.exists(abundance_file)) {
  cat("\n✗ ERROR: Abundance table not found!\n")
  cat("  Expected location:", abundance_file, "\n")
  cat("  Current working directory:", getwd(), "\n\n")
  stop("Cannot proceed without abundance table. Check HARDCODED_ABUNDANCE path.")
}

if (is.null(taxonomy_file)) {
  cat("\n✗ ERROR: No taxonomy file found!\n")
  cat("  Searched in:", HARDCODED_TAXONOMY_DIR, "\n")
  cat("  Current working directory:", getwd(), "\n\n")
  stop("Cannot proceed without taxonomy file. Check HARDCODED_TAXONOMY_DIR path.")
}

# ============================================================================
# READ METADATA (optional)
# ============================================================================
metadata <- NULL
if (!is.null(metadata_file)) {
  if (file.exists(metadata_file)) {
    cat("✓ Reading metadata from:", metadata_file, "\n")
    metadata <- read.delim(metadata_file, 
                          sep = ifelse(grepl("\\.csv$", metadata_file), ",", "\t"),
                          header = TRUE,
                          stringsAsFactors = FALSE)
    cat("  Metadata loaded:", nrow(metadata), "samples\n")
    cat("  Columns:", paste(colnames(metadata), collapse = ", "), "\n\n")
  } else {
    cat("✗ Metadata file not found:", metadata_file, "\n")
    cat("  Proceeding without metadata grouping...\n\n")
    metadata <- NULL
  }
} else {
  cat("ℹ No metadata file provided.\n")
  cat("  Proceeding without metadata grouping...\n\n")
}

# ============================================================================
# READ ABUNDANCE DATA
# ============================================================================
first_line <- readLines(abundance_file, n = 1)
skip_n <- if (grepl("^#\\s*Constructed\\s+from\\s+biom", first_line)) 1 else 0

abundance_data <- read.delim(
  abundance_file,
  header = TRUE,
  row.names = 1,
  check.names = FALSE,
  sep = "\t",
  comment.char = "",
  quote = "",
  skip = skip_n
)

cat("Any duplicated column names? ", anyDuplicated(colnames(abundance_data)) > 0, "\n")
print(colnames(abundance_data)[duplicated(colnames(abundance_data))])
print(head(colnames(abundance_data), 30))

# ---- Fix/validate abundance table column names (must be unique for tibble/tidyr) ----
cn <- colnames(abundance_data)

# Drop columns with blank/NA names (often caused by trailing tabs in header)
blank <- which(is.na(cn) | cn == "")
if (length(blank) > 0) {
  cat("⚠ Dropping", length(blank), "column(s) with blank header in abundance table\n")
  abundance_data <- abundance_data[, -blank, drop = FALSE]
  cn <- colnames(abundance_data)
}

# Hard stop if there are duplicate sample IDs
dup <- cn[duplicated(cn)]
if (length(dup) > 0) {
  cat("\n✗ ERROR: Duplicate sample IDs in abundance table header:\n")
  print(unique(dup))
  stop("feature-table.tsv has duplicate sample column names. Fix the header / upstream samplesheet so sample IDs are unique.")
}

# ============================================================================
# READ TAXONOMY DATA
# ============================================================================
cat("✓ Reading taxonomy from:", taxonomy_file, "\n")
taxonomy_data <- read.delim(taxonomy_file, header = TRUE, row.names = 1, stringsAsFactors = FALSE)
cat("  Taxonomy table:", nrow(taxonomy_data), "ASVs\n")
cat("  Columns:", paste(colnames(taxonomy_data), collapse = ", "), "\n\n")

# ============================================================================
# DATA PREPROCESSING
# ============================================================================

common_asvs <- intersect(rownames(abundance_data), rownames(taxonomy_data))
cat("✓ Matching ASVs:", length(common_asvs), "\n")

if (length(common_asvs) == 0) {
  stop("ERROR: No matching ASVs between abundance and taxonomy tables!")
}

abundance_data <- abundance_data[common_asvs, ]
taxonomy_data <- taxonomy_data[common_asvs, ]

abundance_long <- abundance_data %>%
  rownames_to_column("ASV") %>%
  pivot_longer(cols = -ASV, names_to = "Sample", values_to = "Count")

combined_data <- abundance_long %>%
  left_join(taxonomy_data %>% rownames_to_column("ASV"), by = "ASV")

# ============================================================================
# TAXONOMY CLASSIFICATION LOGIC
# ============================================================================

classify_taxonomy <- function(data) {
  species_col <- if ("Species" %in% colnames(data)) {
    "Species"
  } else if ("species" %in% colnames(data)) {
    "species"
  } else {
    NULL
  }

  genus_col <- if ("Genus" %in% colnames(data)) {
    "Genus"
  } else if ("genus" %in% colnames(data)) {
    "genus"
  } else {
    NULL
  }

  family_col <- if ("Family" %in% colnames(data)) {
    "Family"
  } else if ("family" %in% colnames(data)) {
    "family"
  } else {
    NULL
  }

  result <- data %>%
    mutate(
      family_name = if (!is.null(family_col)) {
        ifelse(!is.na(.data[[family_col]]) & .data[[family_col]] != "",
               sub("\\s*\\(.*\\)", "", .data[[family_col]]),
               "Unclassified")
      } else {
        "Unclassified"
      },

      genus_name = if (!is.null(genus_col)) {
        ifelse(!is.na(.data[[genus_col]]) & .data[[genus_col]] != "",
               sub("\\s*\\(.*\\)", "", .data[[genus_col]]),
               NA_character_)
      } else {
        NA_character_
      },

      species_name = if (!is.null(species_col)) {
        ifelse(!is.na(.data[[species_col]]) & .data[[species_col]] != "",
               sub("\\s*\\(.*\\)", "", .data[[species_col]]),
               NA_character_)
      } else {
        NA_character_
      },

      # IMPORTANT: cap taxonomy labels at GENUS
      DisplayName = case_when(
        !is.na(genus_name) & genus_name != "" ~ paste0(genus_name, " sp."),
        !is.na(family_name) & family_name != "Unclassified" ~ paste0(family_name, " (family)"),
        TRUE ~ "Unclassified"
      )
    )

  return(result)
}

cat("✓ Classifying taxonomy (capped at genus level)\n\n")

classified_data <- classify_taxonomy(combined_data)

# ============================================================================
# AGGREGATE BY DISPLAY NAME
# ============================================================================

aggregated_data <- classified_data %>%
  group_by(Sample, DisplayName) %>%
  summarise(TotalCount = sum(Count), .groups = "drop")

# ========================================================================
# IDENTIFY TOP N TAXA (GLOBALLY)
# ========================================================================

top_taxa <- aggregated_data %>%
  group_by(DisplayName) %>%
  summarise(GlobalCount = sum(TotalCount), .groups = "drop") %>%
  arrange(desc(GlobalCount)) %>%
  slice_head(n = TOP_N) %>%
  pull(DisplayName)

# ---------------------------------------------------------------------------
# RANKED TAXA TABLE + TOP_N CUTOFFS
# ---------------------------------------------------------------------------

ranked_taxa <- aggregated_data %>%
  group_by(DisplayName) %>%
  summarise(GlobalCount = sum(TotalCount), .groups = "drop") %>%
  mutate(
    GlobalPercent = 100 * GlobalCount / sum(GlobalCount)
  ) %>%
  arrange(desc(GlobalCount)) %>%
  mutate(
    Rank = row_number(),
    CumulativePercent = cumsum(GlobalPercent),
    InTopN = Rank <= TOP_N
  )
cutoff_rank <- min(TOP_N, nrow(ranked_taxa))

topN_cutoff_global <- ranked_taxa %>%
  filter(Rank == cutoff_rank) %>%
  pull(GlobalPercent)

topN_total_coverage <- ranked_taxa %>%
  filter(Rank <= TOP_N) %>%
  summarise(Coverage = sum(GlobalPercent)) %>%
  pull(Coverage)

cat(sprintf("Top %d taxa account for %.2f%% of total abundance globally\n",
            cutoff_rank, topN_total_coverage))
cat(sprintf("The %dth-ranked taxon contributes %.2f%% globally\n",
            cutoff_rank, topN_cutoff_global))
cat(sprintf("Therefore, any taxon outside the top %d contributes < %.2f%% globally\n\n",
            cutoff_rank, topN_cutoff_global))

per_sample_taxon_ra <- aggregated_data %>%
  group_by(Sample) %>%
  mutate(
    SampleTotal = sum(TotalCount),
    RelativeAbundance = 100 * TotalCount / SampleTotal
  ) %>%
  ungroup()

non_topN_taxa <- per_sample_taxon_ra %>%
  filter(!DisplayName %in% top_taxa)

max_non_topN_in_any_sample <- if (nrow(non_topN_taxa) > 0) {
  non_topN_taxa %>%
    summarise(MaxRA = max(RelativeAbundance, na.rm = TRUE)) %>%
    pull(MaxRA)
} else {
  NA_real_
}

if (!is.na(max_non_topN_in_any_sample)) {
  cat(sprintf("Largest non-top-%d taxon in any single sample: %.2f%%\n\n",
              TOP_N, max_non_topN_in_any_sample))
} else {
  cat(sprintf("No taxa fall outside the top %d.\n\n", TOP_N))
}

cat(sprintf("✓ Top %d most abundant taxa identified:\n", cutoff_rank))
for (i in seq_along(top_taxa)) {
  cat(sprintf("  %2d. %s\n", i, top_taxa[i]))
}
cat("\n")

plot_data <- aggregated_data %>%
  mutate(TaxonGroup = ifelse(DisplayName %in% top_taxa, DisplayName, "Others (combined)")) %>%
  group_by(Sample, TaxonGroup) %>%
  summarise(TotalCount = sum(TotalCount), .groups = "drop")

plot_data <- plot_data %>%
  group_by(Sample) %>%
  mutate(RelativeAbundance = TotalCount / sum(TotalCount) * 100) %>%
  ungroup()

# =====================================================================
# TRIPLICATE GROUPING (based on _S## suffix)
# Triplicates are: (1,11,21)...(10,20,30), then (31,41,51)...(40,50,60)
# =====================================================================

add_triplicate_info <- function(df) {
  df %>%
    mutate(
      # Extract the numeric S index from "..._S12" etc
      SIndex = suppressWarnings(as.integer(stringr::str_extract(Sample, "(?<=_S)\\d+$"))),

      # Work in blocks of 30 (1-30, 31-60, ...)
      WithinSet = if_else(!is.na(SIndex), (SIndex - 1L) %% 30L + 1L, NA_integer_),
      TriplicateSet = if_else(!is.na(SIndex), (SIndex - 1L) %/% 30L + 1L, NA_integer_),

      # Group index within each set (1..10), replicate position (1..3)
      TriplicateGroupIndex = if_else(!is.na(WithinSet), (WithinSet - 1L) %% 10L + 1L, NA_integer_),
      TriplicatePos        = if_else(!is.na(WithinSet), (WithinSet - 1L) %/% 10L + 1L, NA_integer_),

      # Optional: “base” sample id (nice for labels/debugging)
      TriplicateGroup = stringr::str_replace(Sample, "_[0-9]+_S[0-9]+$", "")
    )
}

get_triplicate_sample_order <- function(df) {
  ord <- df %>%
    distinct(Sample, TriplicateSet, TriplicateGroupIndex, TriplicatePos, SIndex) %>%
    arrange(TriplicateSet, TriplicateGroupIndex, TriplicatePos, SIndex) %>%
    pull(Sample) %>%
    unique()

  # Fallback if parsing fails for some reason:
  if (length(ord) == 0) ord <- sort(unique(df$Sample))
  ord
}

plot_data <- add_triplicate_info(plot_data)

# ============================================================================
# COLOR PALETTE
# ============================================================================

get_taxa_colours <- function(n_taxa) {
  if (HAS_PALS) {
    pals::glasbey(n_taxa)
  } else {
    base_colors <- c(
      RColorBrewer::brewer.pal(12, "Set3"),
      RColorBrewer::brewer.pal(8, "Dark2"),
      RColorBrewer::brewer.pal(9, "Set1"),
      RColorBrewer::brewer.pal(8, "Accent"),
      RColorBrewer::brewer.pal(8, "Set2")
    )
    idx <- c(seq(1, length(base_colors), by = 2), seq(2, length(base_colors), by = 2))
    base_colors <- base_colors[idx]
    rep(base_colors, length.out = n_taxa)
  }
}

taxa_levels <- c(top_taxa, "Others (combined)")
taxa_cols <- get_taxa_colours(length(top_taxa))

color_palette <- setNames(
  c(taxa_cols, "#BDBDBD"),
  taxa_levels
)

# ============================================================================
# CONSISTENT LEGEND RULES (ONE COLUMN)
# ============================================================================
LEGEND_NCOL <- 1
LEGEND_POSITION_DEFAULT <- "right"

apply_legend_rules <- function(p, position = LEGEND_POSITION_DEFAULT) {
  p +
    guides(fill = guide_legend(ncol = LEGEND_NCOL, byrow = TRUE)) +
    theme(
      legend.position = position,
      legend.box = "vertical",
      legend.direction = "vertical",
      legend.title = element_text(size = 10),
      legend.text  = element_text(size = 9),
      legend.key.size = grid::unit(0.4, "cm")
    )
}

# ============================================================================
# MERGE WITH METADATA
# ============================================================================

metadata_clean <- NULL

if (!is.null(metadata)) {
  idx <- grep("^sample", colnames(metadata), ignore.case = TRUE)[1]
  
  if (!is.na(idx)) {
    sample_col <- colnames(metadata)[idx]
    cat("✓ Merging with metadata using column:", sample_col, "\n")
    
    metadata_clean <- metadata
    colnames(metadata_clean)[colnames(metadata_clean) == sample_col] <- "Sample"
    
    plot_data <- plot_data %>%
      left_join(metadata_clean, by = "Sample")
    
    cat(
      "  Metadata columns added:",
      paste(
        setdiff(
          colnames(plot_data),
          c("Sample", "TaxonGroup", "TotalCount", "RelativeAbundance")
        ),
        collapse = ", "
      ),
      "\n\n"
    )
  }
}

# ============================================================================
# CREATE OUTPUT DIRECTORIES
# ============================================================================

base_output_dir <- paste0(
  "output_taxonomy_plots_top", TOP_N, "_",
  tools::file_path_sans_ext(basename(abundance_file))
)
dir.create(base_output_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(file.path(base_output_dir, "individual_samples"), showWarnings = FALSE)
dir.create(file.path(base_output_dir, "all_samples_horizontal"), showWarnings = FALSE)
dir.create(file.path(base_output_dir, "summary_overview"), showWarnings = FALSE)
dir.create(file.path(base_output_dir, "summary_stats"), showWarnings = FALSE)
dir.create(file.path(base_output_dir, "triplicates_pooled"), showWarnings = FALSE)

if (!is.null(metadata)) {
  dir.create(file.path(base_output_dir, "grouped_by_condition"), showWarnings = FALSE)
  dir.create(file.path(base_output_dir, "condition_comparisons"), showWarnings = FALSE)
}

cat("✓ Output directories created in:", base_output_dir, "\n\n")

# ========================================================================
# CONDITION-SPECIFIC TOP N TAXA (POOLED WITHIN CONDITION)
# Keeps the global top-N workflow intact and adds a separate per-condition one
# ========================================================================

condition_ranked_taxa <- NULL
condition_top30_summary <- NULL
condition_plot_data <- NULL

if (!is.null(metadata_clean) && "condition" %in% colnames(metadata_clean)) {
  
  dir.create(file.path(base_output_dir, "condition_top30_pooled"), showWarnings = FALSE)
  
  aggregated_data_condition <- aggregated_data %>%
    left_join(metadata_clean %>% select(Sample, condition), by = "Sample") %>%
    filter(!is.na(condition))
  
  condition_ranked_taxa <- aggregated_data_condition %>%
    group_by(condition, DisplayName) %>%
    summarise(ConditionCount = sum(TotalCount), .groups = "drop") %>%
    group_by(condition) %>%
    arrange(desc(ConditionCount), .by_group = TRUE) %>%
    mutate(
      Rank = row_number(),
      ConditionTotal = sum(ConditionCount),
      ConditionPercent = 100 * ConditionCount / ConditionTotal,
      CumulativePercent = cumsum(ConditionPercent),
      CutoffRank = min(TOP_N, n()),
      InTopN = Rank <= CutoffRank
    ) %>%
    ungroup()
  
  condition_top30_summary <- condition_ranked_taxa %>%
    group_by(condition) %>%
    summarise(
      NTaxa = n(),
      CutoffRank = min(TOP_N, n()),
      TopNCoverage = sum(ConditionPercent[Rank <= min(TOP_N, n())]),
      CutoffTaxonPercent = ConditionPercent[Rank == min(TOP_N, n())][1],
      .groups = "drop"
    ) %>%
    mutate(
      OutsideTopNPercent = 100 - TopNCoverage
    )
  
  condition_top_taxa <- condition_ranked_taxa %>%
    filter(InTopN) %>%
    transmute(condition, DisplayName, KeepTaxon = TRUE)
  
  condition_plot_data <- aggregated_data_condition %>%
    left_join(condition_top_taxa, by = c("condition", "DisplayName")) %>%
    mutate(
      TaxonGroup = ifelse(!is.na(KeepTaxon), DisplayName, "Others (combined)")
    ) %>%
    group_by(condition, TaxonGroup) %>%
    summarise(TotalCount = sum(TotalCount), .groups = "drop") %>%
    group_by(condition) %>%
    mutate(
      RelativeAbundance = 100 * TotalCount / sum(TotalCount)
    ) %>%
    ungroup()
  
  cat("✓ Condition-specific top taxa calculated\n")
  for (i in seq_len(nrow(condition_top30_summary))) {
    cat(sprintf(
      "  %s: top %d taxa cover %.2f%%; outside top %d = %.2f%%\n",
      condition_top30_summary$condition[i],
      condition_top30_summary$CutoffRank[i],
      condition_top30_summary$TopNCoverage[i],
      condition_top30_summary$CutoffRank[i],
      condition_top30_summary$OutsideTopNPercent[i]
    ))
  }
  cat("\n")
}

write.table(
  ranked_taxa,
  file.path(base_output_dir, "summary_stats", paste0("ranked_taxa_top", TOP_N, "_cutoff.tsv")),
  sep = "\t", row.names = FALSE, quote = FALSE
)

non_topN_by_sample <- per_sample_taxon_ra %>%
  filter(!DisplayName %in% top_taxa) %>%
  arrange(desc(RelativeAbundance))

write.table(
  non_topN_by_sample,
  file.path(base_output_dir, "summary_stats", paste0("non_top", TOP_N, "_by_sample.tsv")),
  sep = "\t", row.names = FALSE, quote = FALSE
)

cat("✓ Exported:", file.path(base_output_dir, "summary_stats",
    paste0("ranked_taxa_top", TOP_N, "_cutoff.tsv")), "\n")
cat("✓ Exported:", file.path(base_output_dir, "summary_stats",
    paste0("non_top", TOP_N, "_by_sample.tsv")), "\n\n")

# ============================================================================
# PLOTTING FUNCTION: INDIVIDUAL SAMPLE (HORIZONTAL)
# ============================================================================

plot_single_sample_horizontal <- function(data, sample_name, output_dir) {
  sample_data <- data %>%
    filter(Sample == sample_name) %>%
    mutate(
      TaxonGroup = factor(TaxonGroup, levels = taxa_levels),
      Sample = factor(Sample)  # ensure discrete
    )
  
  p <- ggplot(sample_data, aes(x = RelativeAbundance, y = Sample, fill = TaxonGroup)) +
    geom_col(color = "black", width = 0.8) +  # stacked bar by default
    scale_fill_manual(values = color_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    labs(
      title = paste("Taxonomic Composition:", sample_name),
      x = "Relative Abundance (%)",
      y = NULL,
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      axis.text.y = element_blank(),        # one bar, label in title
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 11),
      legend.position = "right",
      legend.text = element_text(size = 10),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  filename <- file.path(
    output_dir,
    paste0(gsub("[^A-Za-z0-9_-]", "_", sample_name), ".png")
  )
  ggsave(filename, p, width = 12, height = 4, dpi = 300)
  
  return(filename)
}

# ============================================================================
# PLOTTING FUNCTION: MULTI-PANEL OVERVIEW (HORIZONTAL)
# ============================================================================

plot_overview_grid_horizontal <- function(data, samples_subset, page_num, output_dir) {
  grid_data <- data %>%
    filter(Sample %in% samples_subset) %>%
    mutate(
      Sample = factor(Sample, levels = rev(samples_subset)),     # nice top-to-bottom order
      TaxonGroup = factor(TaxonGroup, levels = taxa_levels)
    )
  
  n_samples <- length(samples_subset)
  
  p <- ggplot(grid_data, aes(x = RelativeAbundance, y = Sample, fill = TaxonGroup)) +
    geom_col(color = "black", size = 0.2) +
    scale_fill_manual(values = color_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    labs(
      title = sprintf("Sample Overview - Page %d (Horizontal Bars)", page_num),
      x = "Relative Abundance (%)",
      y = NULL,
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.y = element_text(size = 8),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 9),
      legend.position = "right",
      legend.text = element_text(size = 8),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold")
    ) +
    guides(fill = guide_legend(ncol = 1))
  
  filename <- file.path(output_dir, sprintf("all_samples_page%d.png", page_num))
  plot_height <- 3 + (n_samples * 0.35)   # scale height with number of samples
  ggsave(filename, p, width = 14, height = plot_height, dpi = 300, limitsize = FALSE)
  
  return(filename)
}

# ============================================================================
# PLOTTING FUNCTION: ALL SAMPLES HORIZONTAL (MAIN PLOT)
# ============================================================================

plot_all_samples_horizontal <- function(data, output_dir) {
# Order samples by triplicate groups (S index pattern)
sample_order <- get_triplicate_sample_order(data)
  
  plot_data_ordered <- data %>%
  mutate(
    Sample = factor(Sample, levels = rev(sample_order)),
    TaxonGroup = factor(TaxonGroup, levels = taxa_levels)
  )
  
  # Calculate number of samples and adjust plot height
  n_samples <- length(unique(plot_data_ordered$Sample))
  plot_height <- max(8, n_samples * 0.3)  # Minimum 8 inches, scale with samples
  
  p <- ggplot(plot_data_ordered, aes(x = RelativeAbundance, y = Sample, fill = TaxonGroup)) +
    geom_bar(stat = "identity", color = "black", size = 0.2) +
    scale_fill_manual(values = color_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    labs(
      title = "Taxonomic Composition Across All Samples",
      subtitle = sprintf("Top %d Most Abundant Taxa (samples grouped by triplicates)", length(top_taxa)),
      x = "Relative Abundance (%)",
      y = "Sample",
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10, hjust = 1),
      axis.text.x = element_text(size = 10),
      legend.position = "right",
      legend.text = element_text(size = 9),
      legend.key.size = grid::unit(0.4, "cm"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11)
    ) +
    guides(fill = guide_legend(ncol = 1))
  
  filename <- file.path(output_dir, "all_samples_horizontal.png")
  ggsave(filename, p, width = 14, height = plot_height, dpi = 300, limitsize = FALSE)
  
  cat("✓ Main horizontal plot saved:", filename, "\n")
  cat("  Dimensions:", sprintf("14 x %.1f inches", plot_height), "\n")
  cat("  Samples:", n_samples, "\n\n")
  
  return(filename)
}

# =====================================================================
# PLOTTING FUNCTION: POOLED TRIPLICATES (ONE BAR PER TRIPLICATE GROUP)
# =====================================================================

plot_triplicates_pooled_horizontal <- function(data, output_dir) {

  # Pool (sum) counts across triplicates within each TriplicateGroup
  pooled <- data %>%
    group_by(TriplicateGroup, TaxonGroup) %>%
    summarise(
      TotalCount = sum(TotalCount),
      MinSIndex = min(SIndex, na.rm = TRUE),   # for ordering
      .groups = "drop"
    ) %>%
    group_by(TriplicateGroup) %>%
    mutate(RelativeAbundance = TotalCount / sum(TotalCount) * 100) %>%
    ungroup()

  pooled <- pooled %>% mutate(MinSIndex = ifelse(is.infinite(MinSIndex), NA, MinSIndex))

  # Order triplicate groups by their first S index (so ctrl01 before ctrl02, etc.)
  group_order <- pooled %>%
    distinct(TriplicateGroup, MinSIndex) %>%
    arrange(MinSIndex, TriplicateGroup) %>%
    pull(TriplicateGroup)

  pooled <- pooled %>%
    mutate(
      TriplicateGroup = factor(TriplicateGroup, levels = rev(group_order)),
      TaxonGroup = factor(TaxonGroup, levels = taxa_levels)
    )

  n_groups <- length(unique(pooled$TriplicateGroup))
  plot_height <- max(6, n_groups * 0.35)

  p <- ggplot(pooled, aes(x = RelativeAbundance, y = TriplicateGroup, fill = TaxonGroup)) +
    geom_col(color = "black", size = 0.2) +
    scale_fill_manual(values = color_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    labs(
      title = "Taxonomic Composition (Triplicates pooled)",
      subtitle = sprintf("One bar per triplicate group (%d groups)", n_groups),
      x = "Relative Abundance (%)",
      y = NULL,
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10),
      legend.position = "right",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )

  filename <- file.path(output_dir, "triplicates_pooled_horizontal.png")
  ggsave(filename, p, width = 14, height = plot_height, dpi = 300, limitsize = FALSE)
  cat("✓ Triplicates pooled plot saved:", filename, "\n\n")

  return(filename)
}

# ============================================================================
# PLOTTING FUNCTION: GROUPED BY CONDITION (HORIZONTAL)
# ============================================================================

plot_grouped_horizontal <- function(data, group_name, output_dir) {
  # Order samples within group by dominant taxon
  sample_order <- get_triplicate_sample_order(data)
  
  plot_data_ordered <- data %>%
  mutate(
    Sample = factor(Sample, levels = rev(sample_order)),
    TaxonGroup = factor(TaxonGroup, levels = taxa_levels)
  )
  
  n_samples <- length(unique(plot_data_ordered$Sample))
  plot_height <- max(6, n_samples * 0.4)
  
  p <- ggplot(plot_data_ordered, aes(x = RelativeAbundance, y = Sample, fill = TaxonGroup)) +
    geom_bar(stat = "identity", color = "black", size = 0.2) +
    scale_fill_manual(values = color_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    labs(
      title = paste("Taxonomic Composition:", group_name),
      subtitle = sprintf("%d samples", n_samples),
      x = "Relative Abundance (%)",
      y = "Sample",
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 10),
      axis.text.x = element_text(size = 10),
      legend.position = "right",
      legend.text = element_text(size = 9),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  filename <- file.path(output_dir, paste0(gsub("[^A-Za-z0-9_-]", "_", group_name), "_horizontal.png"))
  ggsave(filename, p, width = 12, height = plot_height, dpi = 300, limitsize = FALSE)
  
  return(filename)
}

# ============================================================================
# PLOTTING FUNCTION: CONDITION COMPARISON (HORIZONTAL WITH FACETS)
# ============================================================================

plot_condition_comparison_horizontal <- function(data, conditions, output_dir) {
  comparison_data <- data %>%
    filter(!is.na(condition) & condition %in% conditions) %>%
    mutate(TaxonGroup = factor(TaxonGroup, levels = taxa_levels))
  
  # Order samples within each condition
  sample_order <- comparison_data %>%
    distinct(Sample, condition, TriplicateSet, TriplicateGroupIndex, TriplicatePos, SIndex) %>%
    arrange(condition, TriplicateSet, TriplicateGroupIndex, TriplicatePos, SIndex) %>%
    pull(Sample) %>%
    unique()

  comparison_data <- comparison_data %>%
    mutate(Sample = factor(Sample, levels = rev(sample_order)))
  
  comparison_name <- paste(conditions, collapse = "_vs_")
    n_samples <- length(unique(comparison_data$Sample))
    plot_height <- max(8, n_samples * 0.35)
  
  p <- ggplot(comparison_data, aes(x = RelativeAbundance, y = Sample, fill = TaxonGroup)) +
    geom_bar(stat = "identity", color = "black", size = 0.2) +
    scale_fill_manual(values = color_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    facet_grid(condition ~ ., scales = "free_y", space = "free_y") +
    labs(
      title = paste("Comparison:", paste(conditions, collapse = " vs ")),
      x = "Relative Abundance (%)",
      y = "Sample",
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_text(size = 9),
      axis.text.x = element_text(size = 10),
      legend.position = "right",
      legend.text = element_text(size = 9),
      strip.text = element_text(size = 11, face = "bold"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold")
    )
  
  filename <- file.path(output_dir, paste0(comparison_name, "_horizontal.png"))
  ggsave(filename, p, width = 12, height = plot_height, dpi = 300, limitsize = FALSE)
  
  return(filename)
}

plot_condition_top30_pooled_horizontal <- function(plot_data, ranked_data, summary_data, condition_name, output_dir) {
  
  cond_top_taxa <- ranked_data %>%
    filter(condition == condition_name, InTopN) %>%
    arrange(Rank) %>%
    pull(DisplayName)
  
  cond_summary <- summary_data %>%
    filter(condition == condition_name)
  
  cond_data <- plot_data %>%
    filter(condition == condition_name) %>%
    mutate(
      condition = factor(condition),
      TaxonGroup = factor(TaxonGroup, levels = c(cond_top_taxa, "Others (combined)"))
    )
  
  cond_cols <- get_taxa_colours(length(cond_top_taxa))
  cond_palette <- setNames(
    c(cond_cols, "#BDBDBD"),
    c(cond_top_taxa, "Others (combined)")
  )
  
  p <- ggplot(cond_data, aes(x = RelativeAbundance, y = condition, fill = TaxonGroup)) +
    geom_col(color = "black", width = 0.8) +
    scale_fill_manual(values = cond_palette, drop = FALSE) +
    scale_x_continuous(expand = c(0, 0), limits = c(0, 100)) +
    labs(
      title = paste("Condition-specific top taxa:", condition_name),
      subtitle = sprintf(
        "Top %d taxa cover %.2f%%; outside top %d = %.2f%%",
        cond_summary$CutoffRank,
        cond_summary$TopNCoverage,
        cond_summary$CutoffRank,
        cond_summary$OutsideTopNPercent
      ),
      x = "Relative Abundance (%)",
      y = NULL,
      fill = "Taxon"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      legend.position = "right",
      legend.text = element_text(size = 9),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5)
    )
  
  filename <- file.path(
    output_dir,
    paste0(gsub("[^A-Za-z0-9_-]", "_", condition_name), "_condition_top30_pooled.png")
  )
  
  ggsave(filename, p, width = 13, height = 4.5, dpi = 300)
  filename
}

# ========================================================================
# GENERATE CONDITION-SPECIFIC TOP N POOLED PLOTS
# ========================================================================

if (!is.null(condition_plot_data)) {
  cat("========================================================================\n")
  cat("Generating Condition-Specific Top Taxa Plots (Pooled)\n")
  cat("========================================================================\n")
  
  condition_top30_files <- c()
  all_conditions <- unique(condition_plot_data$condition)
  
  for (cond in all_conditions) {
    cat("  Condition-specific top taxa:", cond, "...")
    filename <- plot_condition_top30_pooled_horizontal(
      condition_plot_data,
      condition_ranked_taxa,
      condition_top30_summary,
      cond,
      file.path(base_output_dir, "condition_top30_pooled")
    )
    condition_top30_files <- c(condition_top30_files, filename)
    cat(" ✓\n")
  }
  
  cat("✓ Generated", length(condition_top30_files), "condition-specific pooled top-taxa plots\n\n")
}

# ============================================================================
# GENERATE MAIN HORIZONTAL PLOT (ALL SAMPLES)
# ============================================================================

cat("========================================================================\n")
cat("Generating Main Horizontal Plot (All Samples)\n")
cat("========================================================================\n")

main_plot <- plot_all_samples_horizontal(
  plot_data,
  file.path(base_output_dir, "all_samples_horizontal")
)

pooled_trip_plot <- plot_triplicates_pooled_horizontal(
  plot_data,
  file.path(base_output_dir, "triplicates_pooled")
)

# ============================================================================
# GENERATE INDIVIDUAL SAMPLE PLOTS (HORIZONTAL)
# ============================================================================

cat("========================================================================\n")
cat("Generating Individual Sample Plots (Horizontal)\n")
cat("========================================================================\n")

all_samples <- get_triplicate_sample_order(plot_data)
individual_files <- c()

for (sample in all_samples) {
  cat("  Plotting:", sample, "...")
  filename <- plot_single_sample_horizontal(
    plot_data, 
    sample, 
    file.path(base_output_dir, "individual_samples")
  )
  individual_files <- c(individual_files, filename)
  cat(" ✓\n")
}

cat("✓ Generated", length(individual_files), "individual sample plots (horizontal)\n\n")

# ============================================================================
# GENERATE MULTI-PANEL OVERVIEW PLOTS (HORIZONTAL)
# ============================================================================

cat("========================================================================\n")
cat("Generating Multi-Panel Overview Plots (Horizontal)\n")
cat("========================================================================\n")

n_samples <- length(all_samples)
n_pages <- ceiling(n_samples / SAMPLES_PER_PAGE)
overview_files <- c()

for (page in 1:n_pages) {
  start_idx <- ((page - 1) * SAMPLES_PER_PAGE) + 1
  end_idx <- min(page * SAMPLES_PER_PAGE, n_samples)
  samples_subset <- all_samples[start_idx:end_idx]
  
  cat(sprintf("  Page %d/%d: %d samples...", page, n_pages, length(samples_subset)))
  filename <- plot_overview_grid_horizontal(
    plot_data,
    samples_subset,
    page,
    file.path(base_output_dir, "summary_overview")
  )
  overview_files <- c(overview_files, filename)
  cat(" ✓\n")
}

cat("✓ Generated", length(overview_files), "overview page(s) (horizontal)\n\n")

# ============================================================================
# GENERATE GROUPED PLOTS (if metadata available)
# ============================================================================

if (!is.null(metadata) && "condition" %in% colnames(plot_data)) {
  cat("========================================================================\n")
  cat("Generating Grouped Condition Plots (Horizontal)\n")
  cat("========================================================================\n")
  
  conditions <- unique(plot_data$condition[!is.na(plot_data$condition)])
  grouped_files <- c()
  
for (cond in conditions) {
  condition_data <- plot_data %>% filter(.data$condition == cond)

  cat("  Condition:", cond, "...")
  filename <- plot_grouped_horizontal(
    condition_data,
    cond,
    file.path(base_output_dir, "grouped_by_condition")
  )
  grouped_files <- c(grouped_files, filename)
  cat(" ✓\n")
}
  
  cat("✓ Generated", length(grouped_files), "grouped condition plots\n\n")
  
  # Generate pairwise comparisons
  if (length(conditions) >= 2) {
    cat("========================================================================\n")
    cat("Generating Condition Comparison Plots (Horizontal)\n")
    cat("========================================================================\n")
    
    comparison_files <- c()
    
    for (i in 1:(length(conditions) - 1)) {
      for (j in (i + 1):length(conditions)) {
        comparison_pair <- c(conditions[i], conditions[j])
        cat("  Comparing:", paste(comparison_pair, collapse = " vs "), "...")
        filename <- plot_condition_comparison_horizontal(
          plot_data,
          comparison_pair,
          file.path(base_output_dir, "condition_comparisons")
        )
        comparison_files <- c(comparison_files, filename)
        cat(" ✓\n")
      }
    }
    
    cat("✓ Generated", length(comparison_files), "comparison plots\n\n")
  }
}

# ============================================================================
# EXPORT SUMMARY STATISTICS
# ============================================================================

cat("========================================================================\n")
cat("Exporting Summary Statistics\n")
cat("========================================================================\n")

topN_by_sample <- plot_data %>%
  filter(TaxonGroup != "Others (combined)") %>%
  select(Sample, TaxonGroup, TotalCount, RelativeAbundance) %>%
  arrange(Sample, desc(RelativeAbundance))

stats_file1 <- file.path(base_output_dir, "summary_stats", paste0("top", TOP_N, "_by_sample.tsv"))
write.table(topN_by_sample, stats_file1, sep = "\t", row.names = FALSE, quote = FALSE)
cat("✓ Exported:", stats_file1, "\n")

if (!is.null(metadata) && "condition" %in% colnames(plot_data)) {
  topN_by_condition <- plot_data %>%
    filter(TaxonGroup != "Others (combined)") %>%
    group_by(condition, TaxonGroup) %>%
    summarise(
      MeanAbundance = mean(RelativeAbundance),
      SD = sd(RelativeAbundance),
      N = n(),
      .groups = "drop"
    ) %>%
    arrange(condition, desc(MeanAbundance))
  
  stats_file2 <- file.path(base_output_dir, "summary_stats", paste0("top", TOP_N, "_by_condition.tsv"))
  write.table(topN_by_condition, stats_file2, sep = "\t", row.names = FALSE, quote = FALSE)
  cat("✓ Exported:", stats_file2, "\n")
}

abundance_summary <- plot_data %>%
  group_by(TaxonGroup) %>%
  summarise(
    TotalReads = sum(TotalCount),
    MeanRelativeAbundance = mean(RelativeAbundance),
    SD = sd(RelativeAbundance),
    MinAbundance = min(RelativeAbundance),
    MaxAbundance = max(RelativeAbundance),
    .groups = "drop"
  ) %>%
  arrange(desc(TotalReads))

stats_file3 <- file.path(base_output_dir, "summary_stats", "abundance_summary.tsv")
write.table(abundance_summary, stats_file3, sep = "\t", row.names = FALSE, quote = FALSE)
cat("✓ Exported:", stats_file3, "\n\n")

if (!is.null(condition_ranked_taxa)) {
  stats_file4 <- file.path(
    base_output_dir, "summary_stats",
    paste0("condition_ranked_taxa_top", TOP_N, "_cutoff.tsv")
  )
  write.table(condition_ranked_taxa, stats_file4, sep = "\t", row.names = FALSE, quote = FALSE)
  cat("✓ Exported:", stats_file4, "\n")
  
  stats_file5 <- file.path(
    base_output_dir, "summary_stats",
    paste0("condition_top", TOP_N, "_summary.tsv")
  )
  write.table(condition_top30_summary, stats_file5, sep = "\t", row.names = FALSE, quote = FALSE)
  cat("✓ Exported:", stats_file5, "\n")
}

# ============================================================================
# FINAL SUMMARY
# ============================================================================

cat("========================================================================\n")
cat("ANALYSIS COMPLETE\n")
cat("========================================================================\n\n")

cat("📊 Summary:\n")
cat("  - Samples analyzed:", length(unique(plot_data$Sample)), "\n")
cat("  - Top taxa displayed:", length(top_taxa), "\n")
cat("  - Total plots generated:",
   2 + length(individual_files) + length(overview_files) +
    ifelse(exists("grouped_files"), length(grouped_files), 0) +
    ifelse(exists("comparison_files"), length(comparison_files), 0) +
    ifelse(exists("condition_top30_files"), length(condition_top30_files), 0), "\n\n")

cat("📁 Main Output:\n")
cat("  🔍 PRIMARY PLOT (all samples, horizontal bars):\n")
cat("     ", main_plot, "\n\n")

cat("📁 Output Structure:\n")
cat("  ", base_output_dir, "/\n")
cat("   ├── all_samples_horizontal/  (MAIN PLOT - all samples)\n")
cat("   ├── triplicates_pooled/      ( pooled triplicate plot )\n")
cat("   ├── individual_samples/      (", length(individual_files), "horizontal plots )\n")
cat("   ├── summary_overview/        (", length(overview_files), "horizontal pages )\n")
if (exists("condition_top30_files")) {
  cat("   ├── condition_top30_pooled/   (", length(condition_top30_files), "condition-specific pooled plots )\n")
}

if (exists("grouped_files")) {
  cat("   ├── grouped_by_condition/    (", length(grouped_files), "horizontal plots )\n")
}

if (exists("comparison_files")) {
  cat("   ├── condition_comparisons/   (", length(comparison_files), "horizontal plots )\n")
}

cat("   └── summary_stats/           ( TSV files )\n\n")

cat("✨ ALL PLOTS use HORIZONTAL bars for easy comparison!\n")
cat("✨ Main plot: Samples ordered by triplicates\n")
cat("✨ Individual plots: Single horizontal bar per sample\n")
cat("✨ Overview pages: Stacked horizontal mini-plots\n")
cat("✨ All plots saved at 300 DPI for publication quality\n\n")

cat("========================================================================\n")
cat(sprintf("Top %d Taxa (by total abundance):\n", TOP_N))
cat("========================================================================\n")
for (i in seq_along(top_taxa)) {
  cat(sprintf("%2d. %s\n", i, top_taxa[i]))
}
cat("\n")

if (!is.null(metadata) && "condition" %in% colnames(plot_data)) {
  cat("========================================================================\n")
  cat("Conditions Analyzed:\n")
  cat("========================================================================\n")
  condition_summary <- plot_data %>%
    group_by(condition) %>%
    summarise(N_Samples = n_distinct(Sample), .groups = "drop")
  
  for (i in 1:nrow(condition_summary)) {
    cat(sprintf("  %s: %d samples\n", 
                condition_summary$condition[i], 
                condition_summary$N_Samples[i]))
  }
  cat("\n")
}

cat("========================================================================\n")
cat("🎉 SUCCESS! Horizontal bar charts generated.\n")
cat("========================================================================\n\n")

cat("💡 RECOMMENDED VIEWING ORDER:\n")
cat("   1. Main plot (all samples):  ", main_plot, "\n")
cat("   2. Overview pages: ", file.path(base_output_dir, "summary_overview"), "\n")
cat("   3. Individual samples: ", file.path(base_output_dir, "individual_samples"), "\n\n")
cat("   ALL plots now use horizontal bars for easier interpretation!\n")
cat("   You can immediately see dominant taxa at the left of each bar.\n\n")