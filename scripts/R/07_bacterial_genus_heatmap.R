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

ps <- prune_taxa(bacterial_ids, ps)

# 3. Extract abundance matrix
otu <- as(otu_table(ps), "matrix")

if (!taxa_are_rows(ps)) {
  otu <- t(otu)
}

# 4. Calculate relative abundance within each sample
rel <- sweep(otu, 2, colSums(otu), "/")

# 5. Align taxonomy to abundance matrix
tax <- tax[rownames(rel), , drop = FALSE]

genus <- tax[, "Genus"]
genus[is.na(genus) | genus == ""] <- "Unclassified"

# 6. Aggregate abundance by genus within each sample
df <- data.frame(
  Sample = rep(colnames(rel), each = nrow(rel)),
  Genus = rep(genus, times = ncol(rel)),
  RelativeAbundance = as.vector(rel)
)

sample_genus <- aggregate(
  RelativeAbundance ~ Sample + Genus,
  data = df,
  FUN = sum
)

# 7. Calculate mean abundance across samples
genus_means <- aggregate(
  RelativeAbundance ~ Genus,
  data = sample_genus,
  FUN = mean
)

genus_means <- genus_means[
  order(genus_means$RelativeAbundance, decreasing = TRUE),
]

top20 <- head(genus_means$Genus, 20)

# 8. Retain top 20 genera
heatmap_df <- sample_genus[
  sample_genus$Genus %in% top20,
]

# 9. Convert relative abundance to percentage
heatmap_df$Percentage <- heatmap_df$RelativeAbundance * 100

# 10. Set genus ordering by overall mean abundance
heatmap_df$Genus <- factor(
  heatmap_df$Genus,
  levels = rev(top20)
)

# Preserve sample order
heatmap_df$Sample <- factor(
  heatmap_df$Sample,
  levels = colnames(rel)
)

# 11. Save heatmap data
write.csv(
  heatmap_df,
  "results/tables/bacterial_genus_heatmap_data.csv",
  row.names = FALSE
)

# 12. Generate heatmap
p <- ggplot(
  heatmap_df,
  aes(x = Sample, y = Genus, fill = log10(Percentage + 0.01))
) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradient(
    low = "white",
    high = "darkred",
    name = "log10(%)"
  ) +
  labs(
    title = "Distribution of the 20 most abundant bacterial genera",
    subtitle = "Sample-level relative abundance; log10-transformed for visualisation",
    x = "Sample",
    y = "Genus"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(face = "bold")
  )

ggsave(
  "figures/taxonomy/bacterial_genus_heatmap.png",
  plot = p,
  width = 12,
  height = 9,
  dpi = 300
)

cat("\nTop 20 genera used in heatmap:\n")
print(top20)

cat("\nHeatmap data dimensions:\n")
cat("Rows:", nrow(heatmap_df), "\n")
cat("Samples:", length(unique(heatmap_df$Sample)), "\n")
cat("Genera:", length(unique(heatmap_df$Genus)), "\n")

cat("\nOutput files:\n")
files <- c(
  "results/tables/bacterial_genus_heatmap_data.csv",
  "figures/taxonomy/bacterial_genus_heatmap.png"
)

print(data.frame(File = files, Exists = file.exists(files)))

cat("\nHeatmap analysis completed.\n")
