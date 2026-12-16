.libPaths(c("~/R/library", .libPaths()))

library(phyloseq)

# 1. Load cleaned data
ps <- readRDS(
  "results/objects/south_africa_phyloseq_clean.rds"
)

# 2. Retain bacteria only
tax <- as(tax_table(ps), "matrix")
ids <- rownames(tax)[tax[, "Domain"] == "Bacteria"]

ps <- prune_taxa(ids, ps)

# 3. Extract original feature-level abundance
otu <- as(otu_table(ps), "matrix")

if (!taxa_are_rows(ps)) {
  otu <- t(otu)
}

# 4. Calculate relative abundance within each sample
rel <- sweep(otu, 2, colSums(otu), "/")

# 5. Extract taxonomy
tax <- as(tax_table(ps), "matrix")

# 6. Investigate features without genus assignment
missing_genus <- is.na(tax[, "Genus"]) |
                 tax[, "Genus"] == ""

cat("\nFEATURES WITHOUT GENUS ASSIGNMENT:\n")
cat("Number of features:", sum(missing_genus), "\n")

# Summarise unclassified genus abundance by family
unclassified_df <- data.frame(
  Sample = rep(colnames(rel), each = nrow(rel)),
  RelativeAbundance = as.vector(rel),
  Genus = rep(tax[, "Genus"], times = ncol(rel)),
  Family = rep(tax[, "Family"], times = ncol(rel)),
  Phylum = rep(tax[, "Phylum"], times = ncol(rel))
)

unclassified_df <- unclassified_df[
  is.na(unclassified_df$Genus) |
  unclassified_df$Genus == "",
]

unclassified_df$Family[
  is.na(unclassified_df$Family)
] <- "Unclassified family"

unclassified_df$Phylum[
  is.na(unclassified_df$Phylum)
] <- "Unclassified phylum"

family_summary <- aggregate(
  RelativeAbundance ~ Phylum + Family,
  data = unclassified_df,
  FUN = mean
)

family_summary <- family_summary[
  order(family_summary$RelativeAbundance, decreasing = TRUE),
]

family_summary$Percentage <- round(
  family_summary$RelativeAbundance * 100, 3
)

cat("\nUNCLASSIFIED GENUS ABUNDANCE BY FAMILY:\n")
print(
  family_summary[, c("Phylum", "Family", "Percentage")],
  row.names = FALSE
)

# 7. Calculate unclassified genus abundance per sample
unclassified_sample <- aggregate(
  RelativeAbundance ~ Sample,
  data = unclassified_df,
  FUN = sum
)

unclassified_sample$Percentage <- round(
  unclassified_sample$RelativeAbundance * 100, 3
)

cat("\nUNCLASSIFIED GENUS ABUNDANCE PER SAMPLE:\n")
print(
  unclassified_sample[, c("Sample", "Percentage")],
  row.names = FALSE
)

# 8. Investigate Segatella per sample
segatella_ids <- rownames(tax)[
  !is.na(tax[, "Genus"]) &
  tax[, "Genus"] == "Segatella"
]

segatella_abundance <- colSums(
  rel[segatella_ids, , drop = FALSE]
)

segatella_summary <- data.frame(
  Sample = names(segatella_abundance),
  RelativeAbundance = as.numeric(segatella_abundance)
)

segatella_summary$Percentage <- round(
  segatella_summary$RelativeAbundance * 100, 3
)

cat("\nSEGATELLA ABUNDANCE PER SAMPLE:\n")
print(
  segatella_summary[, c("Sample", "Percentage")],
  row.names = FALSE
)

# 9. Save diagnostic outputs
write.csv(
  family_summary,
  "results/tables/unclassified_genus_by_family.csv",
  row.names = FALSE
)

write.csv(
  unclassified_sample,
  "results/tables/unclassified_genus_per_sample.csv",
  row.names = FALSE
)

write.csv(
  segatella_summary,
  "results/tables/segatella_per_sample.csv",
  row.names = FALSE
)

cat("\nQuality-check outputs saved.\n")
