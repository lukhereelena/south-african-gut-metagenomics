.libPaths(c("~/R/library", .libPaths()))

# 1. Define input and output paths
input_file <- "data/processed/merged_geneTPMtable.txt"



output_dir <- "results/tables"

# 2. Load KO table
ko <- read.delim(
  input_file,
  row.names = 1,
  check.names = FALSE,
  quote = ""
)

samples <- grep("^SRR", names(ko), value = TRUE)

ko_matrix <- as.matrix(ko[, samples])
storage.mode(ko_matrix) <- "numeric"

# 3. Calculate KO-level summaries
ko_summary <- data.frame(
  KO = rownames(ko_matrix),
  GeneAnnotation = ko$geneNAME,
  MeanAbundance = rowMeans(ko_matrix),
  MedianAbundance = apply(ko_matrix, 1, median),
  DetectedSamples = rowSums(ko_matrix > 0),
  PrevalencePercentage = rowMeans(ko_matrix > 0) * 100,
  TotalAbundance = rowSums(ko_matrix),
  stringsAsFactors = FALSE
)

# 4. Order by mean abundance
ko_summary <- ko_summary[
  order(ko_summary$MeanAbundance, decreasing = TRUE),
]

# 5. Save complete summary
write.csv(
  ko_summary,
  file.path(output_dir, "KO_abundance_summary.csv"),
  row.names = FALSE
)

# 6. Display top 20 KOs
cat("\n===== TOP 20 KOs BY MEAN ABUNDANCE =====\n")

print(
  head(
    ko_summary[, c(
      "KO",
      "GeneAnnotation",
      "MeanAbundance",
      "PrevalencePercentage"
    )],
    20
  ),
  row.names = FALSE
)

# 7. Display prevalence distribution
cat("\n===== KO PREVALENCE DISTRIBUTION =====\n")

print(
  table(ko_summary$DetectedSamples)
)

cat("\n===== SUMMARY =====\n")
cat("Total KOs:", nrow(ko_summary), "\n")
cat(
  "KOs detected in all samples:",
  sum(ko_summary$DetectedSamples == length(samples)),
  "\n"
)
cat(
  "KOs detected in only one sample:",
  sum(ko_summary$DetectedSamples == 1),
  "\n"
)

cat("\nKO abundance summary saved successfully.\n")
