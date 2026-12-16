.libPaths(c("~/R/library", .libPaths()))

# 1. Load pathway abundance matrix
input_file <- "data/processed/merged_Counts+PWY.txt"

pwy <- read.delim(input_file, check.names = FALSE)

samples <- grep("^SRR", names(pwy), value = TRUE)

# 2. Extract carbohydrate metabolism pathways
carbohydrate <- subset(
  pwy,
  Tier1 == "Metabolism" &
    Tier2 == "Carbohydrate metabolism"
)

# 3. Calculate descriptive statistics across samples
carbohydrate$MeanScore <- rowMeans(
  carbohydrate[, samples, drop = FALSE]
)

carbohydrate$MedianScore <- apply(
  carbohydrate[, samples, drop = FALSE],
  1,
  median
)

carbohydrate$SD <- apply(
  carbohydrate[, samples, drop = FALSE],
  1,
  sd
)

carbohydrate$DetectedSamples <- rowSums(
  carbohydrate[, samples, drop = FALSE] > 0
)

# 4. Order pathways by mean score
carbohydrate <- carbohydrate[
  order(carbohydrate$MeanScore, decreasing = TRUE),
]

# 5. Save pathway-level results
write.csv(
  carbohydrate,
  "results/tables/carbohydrate_pathway_summary.csv",
  row.names = FALSE
)

# 6. Display results
cat("\n===== CARBOHYDRATE METABOLISM PATHWAYS =====\n")
cat("Number of pathways:", nrow(carbohydrate), "\n\n")

print(
  carbohydrate[, c(
    "Tier3",
    "Tier5",
    "MeanScore",
    "MedianScore",
    "SD",
    "DetectedSamples"
  )],
  row.names = FALSE
)

cat("\nResults saved successfully.\n")
