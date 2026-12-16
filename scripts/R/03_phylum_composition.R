.libPaths(c("~/R/library", .libPaths()))

library(phyloseq)
library(ggplot2)

# 1. Load cleaned phyloseq object
ps <- readRDS(
  "results/objects/south_africa_phyloseq_clean.rds"
)

# 2. Aggregate abundance at phylum level
ps_phylum <- tax_glom(
  ps,
  taxrank = "Phylum",
  NArm = FALSE
)

# 3. Convert counts to relative abundance within each sample
ps_phylum_rel <- transform_sample_counts(
  ps_phylum,
  function(x) x / sum(x)
)

# 4. Extract abundance and taxonomy data
abundance <- as(otu_table(ps_phylum_rel), "matrix")

if (!taxa_are_rows(ps_phylum_rel)) {
  abundance <- t(abundance)
}

taxonomy <- as(tax_table(ps_phylum_rel), "matrix")

# 5. Create a long-format data frame
df <- data.frame(
  Feature = rep(rownames(abundance), times = ncol(abundance)),
  Sample = rep(colnames(abundance), each = nrow(abundance)),
  RelativeAbundance = as.vector(abundance),
  Phylum = rep(taxonomy[, "Phylum"], times = ncol(abundance))
)

# 6. Label unclassified phylum assignments
df$Phylum[is.na(df$Phylum)] <- "Unclassified"

# 7. Save complete relative-abundance data
write.csv(
  df,
  "results/tables/phylum_relative_abundance.csv",
  row.names = FALSE
)

# 8. Identify the 10 most abundant phyla across all samples
phylum_totals <- aggregate(
  RelativeAbundance ~ Phylum,
  data = df,
  FUN = mean
)

phylum_totals <- phylum_totals[
  order(phylum_totals$RelativeAbundance, decreasing = TRUE),
]

top10 <- head(phylum_totals$Phylum, 10)

df$Phylum_plot <- ifelse(
  df$Phylum %in% top10,
  df$Phylum,
  "Other"
)

# 9. Summarise abundance for plotting
plot_df <- aggregate(
  RelativeAbundance ~ Sample + Phylum_plot,
  data = df,
  FUN = sum
)

# 10. Generate stacked bar plot
p <- ggplot(
  plot_df,
  aes(x = Sample, y = RelativeAbundance, fill = Phylum_plot)
) +
  geom_col(width = 0.85) +
  scale_y_continuous(
    labels = function(x) paste0(round(x * 100), "%"),
    expand = c(0, 0)
  ) +
  labs(
    title = "Phylum-level microbial composition",
    subtitle = "South African gut microbiome samples",
    x = "Sample",
    y = "Relative abundance",
    fill = "Phylum"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )

# 11. Save plot
ggsave(
  "figures/taxonomy/phylum_composition.png",
  plot = p,
  width = 12,
  height = 7,
  dpi = 300
)

cat("Phylum-level analysis completed.\n")
cat("Number of phyla:", length(unique(df$Phylum)), "\n")
cat("Saved relative-abundance data and phylum composition plot.\n")
print(phylum_totals)
