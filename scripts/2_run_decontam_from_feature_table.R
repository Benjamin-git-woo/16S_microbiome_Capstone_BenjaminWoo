#!/usr/bin/env Rscript

# ---- user settings ----
meta_path  <- "data/metadata_corrected.tsv"
table_path <- "results/qiime2/abundance_tables/feature-table.tsv"

neg_column <- "condition"
neg_value  <- "Blank"

method    <- "prevalence"  
threshold <- 0.5            

out_prefix <- "ampliseq_filtered_prevalence_t0.5"

# ---- force a writable user library ----
user_lib <- Sys.getenv("R_LIBS_USER")
if (user_lib == "") user_lib <- file.path(path.expand("~"), "R", "library")
dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(user_lib, .libPaths()))
cat("Using R library paths:\n"); print(.libPaths())

# ---- install decontam from Bioconductor if missing ----
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", lib = user_lib)
}
options(repos = BiocManager::repositories())

if (!requireNamespace("decontam", quietly = TRUE)) {
  BiocManager::install("decontam", ask = FALSE, update = FALSE, lib = user_lib)
}

suppressPackageStartupMessages(library(decontam))

# ---- read metadata ----
meta <- read.delim(meta_path, sep="\t", header=TRUE, check.names=FALSE,
                   stringsAsFactors=FALSE, quote="", comment.char="")
if (!("sampleID" %in% colnames(meta))) stop("metadata must contain a 'sampleID' column")
if (!(neg_column %in% colnames(meta))) stop("metadata missing neg_column: ", neg_column)
rownames(meta) <- meta$sampleID

# ---- read feature table TSV (features x samples) ----
first_line <- readLines(table_path, n=1)
skip_n <- if (grepl("^#\\s*Constructed\\s+from\\s+biom", first_line)) 1 else 0

tab <- read.delim(table_path, sep="\t", header=TRUE, check.names=FALSE,
                  stringsAsFactors=FALSE, quote="", comment.char="",
                  skip=skip_n)

rownames(tab) <- tab[[1]]
tab <- tab[, -1, drop=FALSE]  # features x samples
tab <- as.matrix(tab)
storage.mode(tab) <- "numeric"
tab[is.na(tab)] <- 0
tab <- round(tab, 0)

# ---- reorder metadata to table column order ----
if (!all(colnames(tab) %in% rownames(meta))) {
  stop("Some table samples are missing from metadata (shouldn't happen given your preflight).")
}
meta <- meta[colnames(tab), , drop=FALSE]

# ---- build neg control vector ----
is_neg <- as.character(meta[[neg_column]]) == neg_value
cat("Neg controls:", sum(is_neg), " / ", length(is_neg), "\n", sep="")
if (sum(is_neg) == 0) stop("No blanks found: ", neg_column, " == ", neg_value)

# ---- decontam expects samples as rows, features as columns ----
counts <- t(tab)  # now samples x features

cat("Running decontam method=", method, " threshold=", threshold, "\n", sep="")

contam <- decontam::isContaminant(
  seqtab = counts,
  method = method,
  neg    = is_neg,
  threshold = threshold
)

# contam is a data.frame with rownames = feature IDs
contam$feature_id <- rownames(contam)

contam_ids <- contam$feature_id[contam$contaminant]
cat("Flagged contaminants:", length(contam_ids), " / ", nrow(contam), "\n", sep="")

# ---- write contaminants report ----
contam_out <- paste0(out_prefix, ".contaminants.tsv")
contam2 <- contam[, c("feature_id", setdiff(colnames(contam), "feature_id"))]
contam2 <- contam2[order(contam2$contaminant, decreasing=TRUE), ]
write.table(contam2, file=contam_out, sep="\t", quote=FALSE, row.names=FALSE)

# ---- filter table (back to features x samples) ----
keep_features <- !(rownames(tab) %in% contam_ids)
tab_clean <- tab[keep_features, , drop=FALSE]

# write decontaminated table (features x samples)
clean_tsv <- paste0(out_prefix, ".decontam.tsv")
write.table(tab_clean, file=clean_tsv, sep="\t", quote=FALSE, col.names=NA)

# also write table without blanks (for downstream)
tab_clean_noblanks <- tab_clean[, !is_neg, drop=FALSE]
clean_nb_tsv <- paste0(out_prefix, ".decontam.no_blanks.tsv")
write.table(tab_clean_noblanks, file=clean_nb_tsv, sep="\t", quote=FALSE, col.names=NA)

# ---- summary ----
sum_out <- paste0(out_prefix, ".summary.txt")
cat(
  "Input table: ", table_path, "\n",
  "Metadata: ", meta_path, "\n",
  "Neg column/value: ", neg_column, " == ", neg_value, "\n",
  "Method: ", method, "\n",
  "Threshold: ", threshold, "\n",
  "Samples: ", ncol(tab), " (blanks=", sum(is_neg), ", non-blanks=", sum(!is_neg), ")\n",
  "Features (input): ", nrow(tab), "\n",
  "Features flagged contaminants: ", length(contam_ids), "\n",
  "Features (kept): ", nrow(tab_clean), "\n",
  file = sum_out,
  sep=""
)

cat("\nWrote:\n  ", contam_out, "\n  ", clean_tsv, "\n  ", clean_nb_tsv, "\n  ", sum_out, "\n", sep="")
