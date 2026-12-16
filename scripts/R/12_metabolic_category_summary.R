.libPaths(c("~/R/library", .libPaths()))

# 1. Load inferred pathway abundance matrix
input_file <- "data/processed/merged_Counts+PWY.txt"

pwy <- read.delim(input_file, check.names = FALSE)

samples <- grep("^SRR", names(pwy), value = TRUE)

# 2. Retain metabolic pathways
metabolism <- subset(pwy, Tier1 == "Metabolism")

# 3. Sum pathway scores within each Tier 2 category and sample
category_summary <- aggregate(
  metabolism[, samples],
  by = list(Category = metabolism$Tier2),
  FUN = sum
)

# 4. Calculate descriptive mean and median across samples
category_summary$MeanAcrossSamples <- rowMeans(
  category_summary[, samples, drop = FALSE]
)

category_summary$MedianAcrossSamples <- apply(
  category_summary[, samples, drop = FALSE],
  1,
  median
)

category_summary$NumberOfPathways <- as.integer(
  table(metabolism$Tier2)[category_summary$Category]
)

# 5. Order by mean pathway score
category_summary <- category_summary[
  order(category_summary$MeanAcrossSamples, decreasing = TRUE),
]

# 6. Save results
write.csv(
  category_summary,
  "results/tables/metabolic_category_summary.csv",
  row.names = FALSE
)

# 7. Display results
cat("\n===== METABOLIC CATEGORY SUMMARY =====\n")

print(
  category_summary[, c(
    "Category",
    "NumberOfPathways",
    "MeanAcrossSamples",
    "MedianAcrossSamples"
  )],
  row.names = FALSE
)

cat("\nResults saved successfully.\n")
