.libPaths(c("~/R/library", .libPaths()))

library(readr)

file <- paste0(
  "data/processed/merged_Counts+PWY.txt"
)

pathway <- read_tsv(file, show_col_types = FALSE)

cat("\n===== PATHWAY TABLE DIMENSIONS =====\n")
cat("Rows:", nrow(pathway), "\n")
cat("Columns:", ncol(pathway), "\n")

cat("\n===== COLUMN NAMES =====\n")
print(names(pathway))

cat("\n===== FIRST 10 PATHWAYS =====\n")
print(head(pathway, 10))

cat("\n===== PATHWAY HIERARCHY =====\n")
for (rank in paste0("Tier", 1:5)) {
  cat("\n", rank, ":\n")
  print(head(sort(table(pathway[[rank]]), decreasing = TRUE), 15))
}

cat("\n===== SAMPLE ABUNDANCE SUMMARY =====\n")
sample_columns <- grep("^SRR", names(pathway), value = TRUE)

print(summary(as.matrix(pathway[, sample_columns])))

cat("\n===== ZERO VALUES PER SAMPLE =====\n")
print(colSums(as.matrix(pathway[, sample_columns]) == 0))

cat("\n===== PATHWAY ABUNDANCE TOTALS =====\n")
print(colSums(as.matrix(pathway[, sample_columns])))

cat("\n===== DUPLICATE PATHWAY NAMES =====\n")
cat("Duplicated PWYname values:",
    sum(duplicated(pathway$PWYname)), "\n")

cat("\n===== INSPECTION COMPLETED =====\n")
