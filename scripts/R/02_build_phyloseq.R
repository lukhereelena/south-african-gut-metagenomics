# ============================================================
# Script: 02_build_phyloseq.R
# Purpose: Construct phyloseq object from South African data
# Dataset: South African gut metagenomic samples
# ============================================================

.libPaths(c("~/R/library", .libPaths()))

library(phyloseq)

# 1. Define input and output paths
base <- "data/processed"

object_dir <- "results/objects"
table_dir <- "results/tables"

dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Temporary output for validation
output_object <- file.path(
  object_dir,
  "south_africa_phyloseq.rds"
)

# 2. Read input files
metadata <- read.delim(
  file.path(base, "mapping_file.txt"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

raw_tax <- read.delim(
  file.path(base, "merged_Counts+Lineage.txt"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# 3. Extract feature IDs and taxonomic lineages
feature_ids <- sub("^id", "", raw_tax[[1]])

components <- strsplit(raw_tax$Lineage, ";", fixed = TRUE)

lineage_matrix <- do.call(
  rbind,
  lapply(components, trimws)
)

rank_names_expected <- c(
  "Domain", "Phylum", "Class", "Order",
  "Family", "Genus", "Species", "TaxID"
)

if (ncol(lineage_matrix) != length(rank_names_expected)) {
  stop("Unexpected number of lineage components.")
}

colnames(lineage_matrix) <- rank_names_expected

# 4. Prepare taxonomy table
taxonomy <- lineage_matrix[
  , rank_names_expected[1:7],
  drop = FALSE
]

rownames(taxonomy) <- feature_ids

# Keep TaxID and original lineage separately
feature_info <- data.frame(
  FeatureID = feature_ids,
  TaxID = lineage_matrix[, "TaxID"],
  Lineage = raw_tax$Lineage,
  stringsAsFactors = FALSE
)

# 5. Extract abundance matrix
sample_ids <- metadata[["#SampleID"]]

if (!all(sample_ids %in% names(raw_tax))) {
  stop("Some metadata samples are missing from the taxonomy table.")
}

abundance <- as.matrix(
  data.frame(
    lapply(raw_tax[sample_ids], as.numeric),
    check.names = FALSE
  )
)

rownames(abundance) <- feature_ids
colnames(abundance) <- sample_ids

if (anyNA(abundance) || any(!is.finite(abundance))) {
  stop("Abundance matrix contains missing or non-finite values.")
}

if (any(abundance < 0)) {
  stop("Negative abundance values detected.")
}

if (any(abundance != round(abundance))) {
  stop("Non-integer abundance values detected; check input semantics.")
}

storage.mode(abundance) <- "integer"

# 6. Prepare sample metadata
rownames(metadata) <- metadata[["#SampleID"]]

# 7. Construct phyloseq object
OTU <- otu_table(abundance, taxa_are_rows = TRUE)
TAX <- tax_table(as.matrix(taxonomy))
SAM <- sample_data(metadata)

ps <- phyloseq(OTU, TAX, SAM)

# 8. Validate object
cat("\n===== PHYLOSEQ OBJECT SUMMARY =====\n")
print(ps)

cat("\n===== DIMENSIONS =====\n")
cat("Features:", ntaxa(ps), "\n")
cat("Samples:", nsamples(ps), "\n")
cat("Number of taxonomy ranks:", length(rank_names(ps)), "\n")

cat("\n===== SAMPLE ABUNDANCE TOTALS =====\n")
print(sample_sums(ps))

cat("\n===== TAXONOMIC RANKS =====\n")
print(rank_names(ps))

# 9. Save phyloseq object and taxonomy tables
saveRDS(ps, output_object)

write.csv(
  feature_info,
  file.path(table_dir, "taxonomic_feature_information.csv"),
  row.names = FALSE
)

write.csv(
  as.data.frame(tax_table(ps)),
  file.path(table_dir, "taxonomy_table.csv"),
  row.names = TRUE
)

cat("\nPhyloseq object saved to:", output_object, "\n")
cat("Taxonomy tables saved to:", table_dir, "\n")
