.libPaths(c("~/R/library", .libPaths()))

# 1. Load original KO abundance matrix
ko_file <- "data/processed/merged_geneTPMtable.txt"

ko <- read.delim(
  ko_file,
  row.names = 1,
  check.names = FALSE,
  quote = ""
)

samples <- grep("^SRR", names(ko), value = TRUE)

m <- as.matrix(ko[, samples])
storage.mode(m) <- "numeric"

# 2. Calculate KO variability
results <- data.frame(
  KO = rownames(m),
  GeneAnnotation = ko$geneNAME,
  MeanAbundance = rowMeans(m),
  SD = apply(m, 1, sd),
  DetectedSamples = rowSums(m > 0)
)

results$CV <- results$SD / results$MeanAbundance

# 3. Retain KOs detected in at least 8 samples
results <- subset(
  results,
  DetectedSamples >= 8 &
    MeanAbundance > 0
)

# 4. Rank by coefficient of variation
results <- results[
  order(results$CV, decreasing = TRUE),
]

# 5. Save results
write.csv(
  results,
  "results/tables/KO_variability_8plus_samples.csv",
  row.names = FALSE
)

# 6. Display the 20 most variable KOs
cat("\n===== TOP 20 MOST VARIABLE PREVALENT KOs =====\n")

print(
  head(
    results[, c(
      "KO",
      "GeneAnnotation",
      "DetectedSamples",
      "MeanAbundance",
      "SD",
      "CV"
    )],
    20
  ),
  row.names = FALSE
)

cat("\nNumber of KOs analysed:", nrow(results), "\n")
