.libPaths(c("~/R/library", .libPaths()))

metadata <- read.delim(
  "data/processed/mapping_file.txt",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

taxonomy <- read.delim(
  "data/processed/merged_Counts+Lineage.txt",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

pathways <- read.delim(
  "data/processed/merged_Counts+PWY.txt",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

samples <- metadata[["#SampleID"]]

inspect_table <- function(data, label, samples) {
  cat("\n====================================\n")
  cat(label, "\n")
  cat("====================================\n")

  cat("Dimensions:", nrow(data), "rows x", ncol(data), "columns\n")
  cat("\nColumn names:\n")
  print(names(data))

  matched <- intersect(samples, names(data))
  cat("\nMatched sample columns:", length(matched), "\n")
  print(matched)

  if (length(matched) > 0) {
    numeric_data <- as.data.frame(
      lapply(data[matched], function(x) as.numeric(as.character(x)))
    )

    cat("\nMissing values:", sum(is.na(numeric_data)), "\n")
    cat("Total zeros:", sum(as.matrix(numeric_data) == 0, na.rm = TRUE), "\n")

    cat("\nSample-level summaries:\n")
    print(data.frame(
      Sample = names(numeric_data),
      Total = colSums(numeric_data, na.rm = TRUE),
      Minimum = sapply(numeric_data, min, na.rm = TRUE),
      Maximum = sapply(numeric_data, max, na.rm = TRUE)
    ))
  }

  cat("\nFirst 3 rows:\n")
  print(head(data, 3))
}

cat("METADATA\n")
print(metadata)
cat("\nSamples:", length(samples), "\n")

inspect_table(taxonomy, "TAXONOMY TABLE", samples)
inspect_table(pathways, "PATHWAY TABLE", samples)
