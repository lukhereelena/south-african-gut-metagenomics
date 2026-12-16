
# ============================================================
# 16. HISTIDINE–UROCANATE-RELATED FUNCTIONAL GENE ANALYSIS
# South African Gut Metagenomics Portfolio
#
# Dataset: PRJNA678454
# Samples: 10 South African shotgun metagenomes
#
# Target genes:
# K01745 - hutH: Histidine ammonia-lyase
# K17363 - urdA: Urocanate reductase
# K01712 - hutU: Urocanate hydratase
#
# Important:
# hutU represents a separate urocanate degradation route.
# Gene abundance does not demonstrate metabolite production,
# enzyme activity, pathway flux, or host metabolic effects.
# ============================================================


# 1. SETUP
# ------------------------------------------------------------

input_file <- "data/processed/merged_geneTPMtable.txt"

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

required_packages <- c("ggplot2")

for (pkg in required_packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(paste("Required package missing:", pkg))
  }
}

library(ggplot2)


# 2. LOAD FULL KO MATRIX
# ------------------------------------------------------------

if (!file.exists(input_file)) {
  stop("Input KO matrix not found: ", input_file)
}

ko <- read.delim(
  input_file,
  check.names = FALSE,
  quote = "",
  stringsAsFactors = FALSE
)

cat("\n===== INPUT MATRIX =====\n")
cat("Rows:", nrow(ko), "\n")
cat("Columns:", ncol(ko), "\n")


# 3. DEFINE TARGET KOs
# ------------------------------------------------------------

target_kos <- c(
  "K01745" = "hutH",
  "K17363" = "urdA",
  "K01712" = "hutU"
)

sample_columns <- colnames(ko)[-(1:2)]

if (length(sample_columns) != 10) {
  stop("Expected exactly 10 sample columns.")
}

if (anyDuplicated(sample_columns)) {
  stop("Duplicate sample identifiers detected.")
}

if (!all(names(target_kos) %in% ko[[1]])) {
  stop("One or more target KOs are missing.")
}

selected <- ko[match(names(target_kos), ko[[1]]), ]

if (anyDuplicated(selected[[1]])) {
  stop("Duplicate target KO identifiers detected.")
}

abundance <- selected[, -(1:2), drop = FALSE]
abundance[] <- lapply(abundance, as.numeric)

rownames(abundance) <- unname(target_kos)

if (anyNA(abundance)) {
  stop("Missing or non-numeric abundance values detected.")
}

if (any(!is.finite(as.matrix(abundance)))) {
  stop("Non-finite abundance values detected.")
}

if (any(as.matrix(abundance) < 0)) {
  stop("Negative abundance values detected.")
}


# 4. SAVE RAW ABUNDANCE TABLE
# ------------------------------------------------------------

raw_output <- data.frame(
  Gene = rownames(abundance),
  abundance,
  check.names = FALSE
)

write.table(
  raw_output,
  "results/tables/ImP_gene_raw_abundance.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\n===== RAW ABUNDANCE =====\n")
print(raw_output)


# 5. LOG2 TRANSFORMATION
# ------------------------------------------------------------

log2_abundance <- log2(as.matrix(abundance) + 1)

log2_output <- data.frame(
  Gene = rownames(log2_abundance),
  log2_abundance,
  check.names = FALSE
)

write.table(
  log2_output,
  "results/tables/ImP_gene_log2_abundance.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


# 6. COMPREHENSIVE DESCRIPTIVE STATISTICS
# ------------------------------------------------------------

raw_stats <- data.frame(
  Gene = rownames(abundance),
  DetectedSamples = apply(abundance, 1, function(x) {
    sum(x > 0)
  }),
  RawMean = apply(abundance, 1, mean),
  RawMedian = apply(abundance, 1, median),
  RawSD = apply(abundance, 1, sd),
  RawMinimum = apply(abundance, 1, min),
  RawMaximum = apply(abundance, 1, max)
)

log_stats <- data.frame(
  Gene = rownames(log2_abundance),
  Log2Mean = apply(log2_abundance, 1, mean),
  Log2Median = apply(log2_abundance, 1, median),
  Log2SD = apply(log2_abundance, 1, sd),
  Log2Minimum = apply(log2_abundance, 1, min),
  Log2Maximum = apply(log2_abundance, 1, max)
)

comprehensive_stats <- merge(
  raw_stats,
  log_stats,
  by = "Gene",
  sort = FALSE
)

write.table(
  comprehensive_stats,
  "results/tables/ImP_gene_comprehensive_descriptive_statistics.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\n===== DESCRIPTIVE STATISTICS =====\n")
print(comprehensive_stats)


# 7. LOG2 DESCRIPTIVE STATISTICS
# ------------------------------------------------------------

log2_stats <- log_stats

write.table(
  log2_stats,
  "results/tables/ImP_gene_log2_descriptive_statistics.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


# 8. PAIRWISE SPEARMAN CORRELATIONS
# ------------------------------------------------------------

gene_pairs <- combn(rownames(abundance), 2)

correlation_results <- data.frame()

for (i in seq_len(ncol(gene_pairs))) {

  gene1 <- gene_pairs[1, i]
  gene2 <- gene_pairs[2, i]

  test <- cor.test(
    as.numeric(abundance[gene1, ]),
    as.numeric(abundance[gene2, ]),
    method = "spearman",
    exact = FALSE
  )

  correlation_results <- rbind(
    correlation_results,
    data.frame(
      Gene_1 = gene1,
      Gene_2 = gene2,
      Spearman_rho = unname(test$estimate),
      p_value = test$p.value,
      n = length(sample_columns)
    )
  )
}

correlation_results$Adjusted_p_BH <- p.adjust(
  correlation_results$p_value,
  method = "BH"
)

write.table(
  correlation_results,
  "results/tables/ImP_gene_pairwise_correlations.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("\n===== SPEARMAN CORRELATIONS =====\n")
print(correlation_results)


# 9. RAW ABUNDANCE HEATMAP
# ------------------------------------------------------------

png(
  "results/figures/core_ImP_KO_abundance_heatmap.png",
  width = 2400,
  height = 1600,
  res = 200
)

heatmap(
  as.matrix(abundance),
  Rowv = NA,
  Colv = NA,
  scale = "none",
  col = colorRampPalette(
    c("lightyellow", "orange", "red", "darkred")
  )(100),
  margins = c(10, 8),
  main = "Histidine and Urocanate-Related KO Abundance"
)

dev.off()


# 10. LOG2 HEATMAP WITH LEGEND
# ------------------------------------------------------------

log2_heatmap_data <- as.data.frame(as.table(log2_abundance))
colnames(log2_heatmap_data) <- c("Gene", "Sample", "Log2Abundance")

p_heatmap <- ggplot2::ggplot(
  log2_heatmap_data,
  ggplot2::aes(x = Sample, y = Gene, fill = Log2Abundance)
) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::scale_fill_gradientn(
    colors = c("lightyellow", "orange", "red", "darkred"),
    name = "log2(abundance + 1)"
  ) +
  ggplot2::labs(
    title = "Histidine and Urocanate-Related KO Abundance",
    x = "Sample",
    y = "Gene"
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
    panel.grid = ggplot2::element_blank()
  )

ggplot2::ggsave(
  "results/figures/core_ImP_KO_abundance_heatmap_log2_legend.png",
  plot = p_heatmap,
  width = 12,
  height = 8,
  dpi = 300
)


# 11. SAMPLE-LEVEL ABUNDANCE PROFILE
# ------------------------------------------------------------

profile_data <- data.frame(
  Sample = rep(sample_columns, times = 3),
  Gene = rep(rownames(abundance), each = length(sample_columns)),
  Abundance = as.vector(t(as.matrix(abundance)))
)

profile_data$Gene <- factor(
  profile_data$Gene,
  levels = c("hutH", "urdA", "hutU")
)

profile_plot <- ggplot(
  profile_data,
  aes(
    x = Sample,
    y = Abundance,
    group = Gene,
    colour = Gene,
    shape = Gene,
    linetype = Gene
  )
) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 3) +
  labs(
    title = "Sample-Level Histidine and Urocanate-Related Gene Abundance",
    x = "South African metagenomic samples",
    y = "KO abundance",
    colour = "Gene",
    shape = "Gene",
    linetype = "Gene"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5
    ),
    plot.title = element_text(
      hjust = 0.5
    )
  )

ggsave(
  "results/figures/ImP_gene_abundance_profiles_reproduced.png",
  plot = profile_plot,
  width = 12,
  height = 7,
  dpi = 300
)


# 12. COMPLETION SUMMARY
# ------------------------------------------------------------

cat("\n========================================\n")
cat("HISTIDINE–UROCANATE ANALYSIS COMPLETED\n")
cat("========================================\n")

cat("\nTables generated:\n")
cat("- ImP_gene_raw_abundance.tsv\n")
cat("- ImP_gene_log2_abundance.tsv\n")
cat("- ImP_gene_comprehensive_descriptive_statistics.tsv\n")
cat("- ImP_gene_log2_descriptive_statistics.tsv\n")
cat("- ImP_gene_pairwise_correlations.tsv\n")

cat("\nFigures generated:\n")
cat("- core_ImP_KO_abundance_heatmap.png\n")
cat("- core_ImP_KO_abundance_heatmap_legend.png\n")
cat("- ImP_gene_abundance_profiles_reproduced.png\n")

cat("\nAll outputs saved under results/.\n")
