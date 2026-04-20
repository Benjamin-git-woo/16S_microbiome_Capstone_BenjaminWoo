#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

cont_path <- if (length(args) >= 1) args[1] else "ampliseq_filtered_prevalence_t0.5.contaminants.tsv"
ft_path   <- if (length(args) >= 2) args[2] else "results/qiime2/abundance_tables/feature-table.tsv"
meta_path <- if (length(args) >= 3) args[3] else "data/metadata_corrected.tsv"
tax_path  <- if (length(args) >= 4) args[4] else "results/dada2/ASV_tax_species.silva.tsv"
out_path  <- if (length(args) >= 5) args[5] else sub("\\.tsv$", ".annotated.tsv", cont_path)

cat("Contaminants: ", cont_path, "\n", sep="")
cat("Feature table: ", ft_path, "\n", sep="")
cat("Metadata: ", meta_path, "\n", sep="")
cat("Taxonomy: ", tax_path, "\n", sep="")
cat("Output: ", out_path, "\n\n", sep="")

# --- read contaminants ---
cont <- read.delim(cont_path, sep="\t", header=TRUE, check.names=FALSE, stringsAsFactors=FALSE)

# --- read metadata ---
meta <- read.delim(meta_path, sep="\t", header=TRUE, check.names=FALSE, stringsAsFactors=FALSE)
if (!all(c("sampleID","condition") %in% colnames(meta))) {
  stop("metadata must have columns: sampleID, condition")
}
rownames(meta) <- meta$sampleID
blank_ids <- meta$sampleID[meta$condition == "Blank"]
samp_ids  <- meta$sampleID[meta$condition != "Blank"]

if (length(blank_ids) == 0) stop("No blanks found in metadata where condition == 'Blank'.")

# --- read feature table (features x samples) ---
first_line <- readLines(ft_path, n=1)
skip_n <- if (grepl("^#\\s*Constructed\\s+from\\s+biom", first_line)) 1 else 0

ft <- read.delim(ft_path, sep="\t", header=TRUE, row.names=1, check.names=FALSE,
                 stringsAsFactors=FALSE, quote="", comment.char="", skip=skip_n)

# --- align sample columns ---
missing_meta <- setdiff(colnames(ft), rownames(meta))
if (length(missing_meta) > 0) {
  stop("Samples in feature table missing from metadata: ", paste(missing_meta, collapse=", "))
}

blank_cols <- intersect(colnames(ft), blank_ids)
samp_cols  <- intersect(colnames(ft), samp_ids)

# --- compute blank-vs-sample evidence ---
ft_mat <- as.matrix(ft)
storage.mode(ft_mat) <- "numeric"
ft_mat[is.na(ft_mat)] <- 0

prev_blank  <- if (length(blank_cols) > 0) rowSums(ft_mat[, blank_cols, drop=FALSE] > 0) else rep(0, nrow(ft_mat))
prev_sample <- if (length(samp_cols)  > 0) rowSums(ft_mat[, samp_cols,  drop=FALSE] > 0) else rep(0, nrow(ft_mat))

reads_blank  <- if (length(blank_cols) > 0) rowSums(ft_mat[, blank_cols, drop=FALSE]) else rep(0, nrow(ft_mat))
reads_sample <- if (length(samp_cols)  > 0) rowSums(ft_mat[, samp_cols,  drop=FALSE]) else rep(0, nrow(ft_mat))

frac_blank  <- prev_blank / max(1, length(blank_cols))
frac_sample <- prev_sample / max(1, length(samp_cols))
# ratio >1 means "more prevalent in blanks"
prev_ratio <- (frac_blank + 1e-9) / (frac_sample + 1e-9)

read_frac_blank <- reads_blank / pmax(1, (reads_blank + reads_sample))

evidence <- data.frame(
  feature_id = rownames(ft_mat),
  prev_blank = prev_blank,
  prev_sample = prev_sample,
  frac_blank = frac_blank,
  frac_sample = frac_sample,
  prev_ratio = prev_ratio,
  reads_blank = reads_blank,
  reads_sample = reads_sample,
  read_frac_blank = read_frac_blank,
  stringsAsFactors = FALSE
)

# --- read taxonomy (rows = ASVs) ---
tax <- read.delim(tax_path, sep="\t", header=TRUE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)

pick_col <- function(df, candidates) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(NULL)
  hit[1]
}

species_col <- pick_col(tax, c("Species","species"))
genus_col   <- pick_col(tax, c("Genus","genus"))
family_col  <- pick_col(tax, c("Family","family"))

clean_tax <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ""
  sub("\\s*\\(.*\\)$", "", x)  # remove trailing "(0.97)" etc if present
}

species <- if (!is.null(species_col)) clean_tax(tax[[species_col]]) else rep("", nrow(tax))
genus   <- if (!is.null(genus_col))   clean_tax(tax[[genus_col]])   else rep("", nrow(tax))
family  <- if (!is.null(family_col))  clean_tax(tax[[family_col]])  else rep("", nrow(tax))

label <- ifelse(species != "", species,
         ifelse(genus != "", paste0(genus, " sp."),
         ifelse(family != "", paste0(family, " (family)"), "Unclassified")))

tax_annot <- data.frame(
  feature_id = rownames(tax),
  Species = species,
  Genus = genus,
  Family = family,
  DisplayName = label,
  stringsAsFactors = FALSE
)

# --- merge everything (keep all cont rows) ---
# cont has feature_id; join via match (base-R, no extra packages)
m1 <- match(cont$feature_id, evidence$feature_id)
m2 <- match(cont$feature_id, tax_annot$feature_id)

out <- cont
out$DisplayName <- tax_annot$DisplayName[m2]
out$Genus <- tax_annot$Genus[m2]
out$Species <- tax_annot$Species[m2]
out$Family <- tax_annot$Family[m2]

out$prev_blank <- evidence$prev_blank[m1]
out$prev_sample <- evidence$prev_sample[m1]
out$frac_blank <- evidence$frac_blank[m1]
out$frac_sample <- evidence$frac_sample[m1]
out$prev_ratio <- evidence$prev_ratio[m1]
out$reads_blank <- evidence$reads_blank[m1]
out$reads_sample <- evidence$reads_sample[m1]
out$read_frac_blank <- evidence$read_frac_blank[m1]

# Sort: contaminants first, then strongest p
if ("p" %in% colnames(out)) {
  out <- out[order(out$contaminant, out$p, decreasing=FALSE, na.last=TRUE), ]
} else {
  out <- out[order(out$contaminant, decreasing=TRUE), ]
}

write.table(out, file=out_path, sep="\t", quote=FALSE, row.names=FALSE)

cat("Done.\n")
cat("Wrote annotated file: ", out_path, "\n\n", sep="")

# Print a quick “top contaminants” glance
top <- out[out$contaminant == TRUE, ]
if (nrow(top) > 0) {
  cat("Top contaminants (first 10):\n")
  top10 <- head(top, 10)
  for (i in seq_len(nrow(top10))) {
    cat(sprintf("  %2d) %s | prev_blank=%s prev_sample=%s | prev_ratio=%.2f | p=%s\n",
                i,
                ifelse(is.na(top10$DisplayName[i]) || top10$DisplayName[i]=="", top10$feature_id[i], top10$DisplayName[i]),
                top10$prev_blank[i], top10$prev_sample[i], top10$prev_ratio[i],
                if ("p" %in% colnames(top10)) as.character(top10$p[i]) else "NA"))
  }
}
