# ============================================================
# Script: 02b_clean_phyloseq.R
# Purpose: Clean placeholder NA values in taxonomy annotations
# Dataset: South African gut metagenomic samples
# ============================================================

.libPaths(c("~/R/library", .libPaths()))

library(phyloseq)

# 1. Define input and output paths
input_file <- "results/objects/south_africa_phyloseq.rds"
output_file <- "results/objects/south_africa_phyloseq_clean.rds"

# 2. Load phyloseq object
ps <- readRDS(input_file)

# 3. Preserve original data for validation
original_samples <- sample_names(ps)
original_features <- taxa_names(ps)
original_abundance <- as(otu_table(ps), "matrix")

# 4. Extract taxonomy matrix
tax_mat <- as(tax_table(ps), "matrix")

# 5. Check existing missing values and placeholders
existing_missing <- sum(is.na(tax_mat))
placeholder_count <- sum(tax_mat == "NA", na.rm = TRUE)

cat("Existing missing taxonomy entries:", existing_missing, "\n")
cat("Literal NA placeholders:", placeholder_count, "\n")

if (existing_missing > 0) {
  stop("Input already contains missing taxonomy values. Review before cleaning.")
}

# 6. Convert literal NA strings to actual missing values
tax_mat[tax_mat == "NA"] <- NA

# 7. Replace taxonomy table
tax_table(ps) <- tax_table(tax_mat)

# 8. Validate cleaned object
cleaned_taxonomy <- as(tax_table(ps), "matrix")
cleaned_abundance <- as(otu_table(ps), "matrix")

stopifnot(
  identical(sample_names(ps), original_samples),
  identical(taxa_names(ps), original_features),
  identical(cleaned_abundance, original_abundance),
  sum(is.na(cleaned_taxonomy)) == placeholder_count
)

cat("\n===== CLEANING VALIDATION =====\n")
cat("Cleaned taxonomy entries:", sum(is.na(cleaned_taxonomy)), "\n")
cat("Abundance matrix unchanged: TRUE\n")
cat("Sample identifiers unchanged: TRUE\n")
cat("Feature identifiers unchanged: TRUE\n")

# 9. Save cleaned phyloseq object
saveRDS(ps, output_file)

cat("\nCleaned phyloseq object saved to:", output_file, "\n")
