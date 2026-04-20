meta_path  <- "data/metadata_corrected.tsv"
table_path <- "results/qiime2/abundance_tables/feature-table.tsv"

# ---- read metadata ----
meta <- read.delim(meta_path, sep="\t", header=TRUE, check.names=FALSE,
                   stringsAsFactors=FALSE, quote="", comment.char="")
if (!("sampleID" %in% colnames(meta))) {
  stop("Expected a 'sampleID' column in metadata. Found: ",
       paste(colnames(meta), collapse=", "))
}
rownames(meta) <- meta$sampleID

# ---- read feature table TSV ----
# This is to cover nf-core exporting a BIOM-converted TSV with a first comment line like:
# "# Constructed from biom file"
first_line <- readLines(table_path, n=1)
skip_n <- if (grepl("^#\\s*Constructed\\s+from\\s+biom", first_line)) 1 else 0

tab <- read.delim(table_path, sep="\t", header=TRUE, check.names=FALSE,
                  stringsAsFactors=FALSE, quote="", comment.char="",
                  skip=skip_n)

# First column is feature IDs (often "#OTU ID" or "Feature ID")
rownames(tab) <- tab[[1]]
tab <- tab[, -1, drop=FALSE]  # features x samples

table_samples <- colnames(tab)
meta_samples  <- rownames(meta)

cat("Samples in table:    ", length(table_samples), "\n")
cat("Samples in metadata: ", length(meta_samples), "\n\n")

in_table_not_meta <- setdiff(table_samples, meta_samples)
in_meta_not_table <- setdiff(meta_samples, table_samples)

cat("In table but not metadata (n=", length(in_table_not_meta), "):\n", sep="")
if (length(in_table_not_meta)) print(in_table_not_meta) else cat("  (none)\n")

cat("\nIn metadata but not table (n=", length(in_meta_not_table), "):\n", sep="")
if (length(in_meta_not_table)) print(in_meta_not_table) else cat("  (none)\n")

# Extra checks
cat("\nFirst few sample IDs in table:\n")
print(head(table_samples, 10))

cat("\nFirst few sample IDs in metadata:\n")
print(head(meta_samples, 10))

cat("\nDone.\n")
