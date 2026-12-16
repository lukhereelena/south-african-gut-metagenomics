.libPaths(c("~/R/library", .libPaths()))

library(phyloseq)
library(ggplot2)

# 1. Load cleaned phyloseq object
ps <- readRDS(
  "results/objects/south_africa_phyloseq_clean.rds"
)

# 2. Retain bacterial features only
tax <- as(tax_table(ps), "matrix")
bacterial_ids <- rownames(tax)[tax[, "Domain"] == "Bacteria"]

ps_bacteria <- prune_taxa(bacterial_ids, ps)

cat("Bacterial features retained:", ntaxa(ps_bacteria), "\n")
cat("Samples:", nsamples(ps_bacteria), "\n")

# 3. Aggregate abundance at genus level
ps_genus <- tax_glom(
  ps_bacteria,
  taxrank = "Genus",
  NArm = FALSE
)

cat("Genus-level features:", ntaxa(ps_genus), "\n")

# 4. Calculate relative abundance within each sample
ps_genus_rel <- transform_sample_counts(
  ps_genus,
  function(x) x / sum(x)
)

# 5. Extract abundance and taxonomy
abundance <- as(otu_table(ps_genus_rel), "matrix")

if (!taxa_are_rows(ps_genus_rel)) {
  abundance <- t(abundance)
}

taxonomy <- as(tax_table(ps_genus_rel), "matrix")

# 6. Build long-format dataset
df <- data.frame(
  Feature = rep(rownames(abundance), times = ncol(abundance)),
  Sample = rep(colnames(abundance), each = nrow(abundance)),
  RelativeAbundance = as.vector(abundance),
  Genus = rep(taxonomy[, "Genus"], times = ncol(abundance))
)

df$Genus[is.na(df$Genus)] <- "Unclassified"

# 7. Save complete genus-level abundance data
write.csv(
  df,
  "results/tables/bacterial_genus_relative_abundance.csv",
  row.names = FALSE
)

# 8. Aggregate features by genus within each sample
sample_genus <- aggregate(
  RelativeAbundance ~ Sample + Genus,
  data = df,
  FUN = sum
)

# 9. Calculate mean relative abundance across samples
genus_means <- aggregate(
  RelativeAbundance ~ Genus,
  data = sample_genus,
  FUN = mean
)

genus_means <- genus_means[
  order(genus_means$RelativeAbundance, decreasing = TRUE),
]

write.csv(
  genus_means,
  "results/tables/bacterial_genus_mean_abundance.csv",
  row.names = FALSE
)

# 10. Select the 20 most abundant genera
top20 <- head(genus_means$Genus, 20)

df$Genus_plot <- ifelse(
  df$Genus %in% top20,
  df$Genus,
  "Other"
)

# 11. Prepare plotting data
plot_df <- aggregate(
  RelativeAbundance ~ Sample + Genus_plot,
  data = df,
  FUN = sum
)

# 12. Plot genus-level bacterial composition
p <- ggplot(
  plot_df,
  aes(x = Sample, y = RelativeAbundance, fill = Genus_plot)
) +
  geom_col(width = 0.85) +
  scale_y_continuous(
    labels = function(x) paste0(round(x * 100), "%"),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  labs(
    title = "Bacterial community composition at genus level",
    subtitle = "Top 20 genera; remaining genera grouped as Other",
    x = "Sample",
    y = "Relative abundance (%)",
    fill = "Genus"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  "figures/taxonomy/bacterial_genus_composition.png",
  plot = p,
  width = 14,
  height = 8,
  dpi = 300
)

# 13. Print the 20 most abundant genera
cat("\nTOP 20 BACTERIAL GENERA:\n")

top20_results <- head(genus_means, 20)
top20_results$Percentage <- round(
  top20_results$RelativeAbundance * 100, 3
)

print(
  top20_results[, c("Genus", "Percentage")],
  row.names = FALSE
)

# 14. Validate sample totals
cat("\nRELATIVE ABUNDANCE TOTALS PER SAMPLE:\n")
print(
  aggregate(
    RelativeAbundance ~ Sample,
    data = df,
    FUN = sum
  )
)

cat("\nAnalysis completed. Outputs saved.\n")
