.libPaths(c("~/R/library", .libPaths()))

library(phyloseq)
library(ggplot2)

# 1. Load cleaned phyloseq object
ps <- readRDS(
  "results/objects/south_africa_phyloseq_clean.rds"
)

# 2. Retain only features assigned to Bacteria
tax <- as(tax_table(ps), "matrix")
bacterial_ids <- rownames(tax)[tax[, "Domain"] == "Bacteria"]

ps_bacteria <- prune_taxa(bacterial_ids, ps)

cat("Bacterial features retained:", ntaxa(ps_bacteria), "\n")
cat("Samples:", nsamples(ps_bacteria), "\n")

# 3. Aggregate bacterial abundance at phylum level
ps_phylum <- tax_glom(
  ps_bacteria,
  taxrank = "Phylum",
  NArm = FALSE
)

# 4. Convert to relative abundance within each sample
ps_phylum_rel <- transform_sample_counts(
  ps_phylum,
  function(x) x / sum(x)
)

# 5. Extract abundance and taxonomy
abundance <- as(otu_table(ps_phylum_rel), "matrix")

if (!taxa_are_rows(ps_phylum_rel)) {
  abundance <- t(abundance)
}

taxonomy <- as(tax_table(ps_phylum_rel), "matrix")

# 6. Build long-format dataset
df <- data.frame(
  Feature = rep(rownames(abundance), times = ncol(abundance)),
  Sample = rep(colnames(abundance), each = nrow(abundance)),
  RelativeAbundance = as.vector(abundance),
  Phylum = rep(taxonomy[, "Phylum"], times = ncol(abundance))
)

df$Phylum[is.na(df$Phylum)] <- "Unclassified"

# 7. Save complete bacterial phylum abundance data
write.csv(
  df,
  "results/tables/bacterial_phylum_relative_abundance.csv",
  row.names = FALSE
)

# 8. Calculate mean phylum abundance across samples
sample_phylum <- aggregate(
  RelativeAbundance ~ Sample + Phylum,
  data = df,
  FUN = sum
)

phylum_means <- aggregate(
  RelativeAbundance ~ Phylum,
  data = sample_phylum,
  FUN = mean
)

phylum_means <- phylum_means[
  order(phylum_means$RelativeAbundance, decreasing = TRUE),
]

write.csv(
  phylum_means,
  "results/tables/bacterial_phylum_mean_abundance.csv",
  row.names = FALSE
)

# 9. Select the 10 most abundant phyla
top10 <- head(phylum_means$Phylum, 10)

df$Phylum_plot <- ifelse(
  df$Phylum %in% top10,
  df$Phylum,
  "Other"
)

# 10. Summarise for plotting
plot_df <- aggregate(
  RelativeAbundance ~ Sample + Phylum_plot,
  data = df,
  FUN = sum
)

# 11. Plot bacterial composition
p <- ggplot(
  plot_df,
  aes(x = Sample, y = RelativeAbundance, fill = Phylum_plot)
) +
  geom_col(width = 0.85) +
  scale_y_continuous(
    labels = function(x) paste0(round(x * 100), "%"),
    limits = c(0, 1),
    expand = c(0, 0)
  ) +
  labs(
    title = "Bacterial community composition at phylum level",
    subtitle = "Relative abundance calculated within bacterial reads",
    x = "Sample",
    y = "Relative abundance (%)",
    fill = "Phylum"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  "figures/taxonomy/bacterial_phylum_composition.png",
  plot = p,
  width = 12,
  height = 7,
  dpi = 300
)

cat("\nBACTERIAL PHYLUM COMPOSITION:\n")
print(phylum_means, row.names = FALSE)

cat("\nAnalysis completed. Outputs saved.\n")
