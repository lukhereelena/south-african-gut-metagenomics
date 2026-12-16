# ============================================================
# Script: 15_compare_sample_qc.R
# Purpose: Compare sequencing quality and Kraken2 classification
# Dataset: South African gut metagenomic samples
# ============================================================

# 1. Define directories
QC <- "data/qc"
OUT <- "results/qc"

dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# 2. Identify Fastp logs
files <- list.files(
  QC,
  pattern = "_fastplog.txt$",
  full.names = TRUE
)

if (length(files) != 10) {
  stop("Expected 10 Fastp logs, found: ", length(files))
}

# 3. Extract numeric values from log lines
extract_start_number <- function(lines, pattern, index = 1) {
  x <- grep(pattern, lines, value = TRUE)

  if (length(x) < index) return(NA_real_)

  as.numeric(sub("^\\s*([0-9.]+).*", "\\1", x[index]))
}

extract_percentage <- function(lines, pattern, index = 1) {
  x <- grep(pattern, lines, value = TRUE)

  if (length(x) < index) return(NA_real_)

  as.numeric(
    sub(".*\\(([0-9.]+)%\\).*", "\\1", x[index])
  )
}

extract_colon_number <- function(lines, pattern) {
  x <- grep(pattern, lines, value = TRUE)

  if (length(x) == 0) return(NA_real_)

  as.numeric(
    sub(".*: *([0-9.]+).*", "\\1", x[1])
  )
}

# 4. Process each sample
results <- lapply(files, function(f) {

  lines <- readLines(f, warn = FALSE)

  sample <- sub(
    "_fastplog.txt$",
    "",
    basename(f)
  )

  contamination_file <- file.path(
    QC,
    paste0(sample, "_kr2_contamLOG.txt")
  )

  if (!file.exists(contamination_file)) {
    stop("Missing Kraken2 log for sample: ", sample)
  }

  contam <- readLines(contamination_file, warn = FALSE)

  total_reads <- grep(
    "^total reads:",
    lines,
    value = TRUE
  )

  if (length(total_reads) < 3) {
    stop("Incomplete Fastp read statistics for: ", sample)
  }

  data.frame(
    Sample = sample,

    RawReadPairs = as.numeric(
      sub(".*: *", "", total_reads[1])
    ),

    FilteredReadPairs = as.numeric(
      sub(".*: *", "", total_reads[3])
    ),

    Read1_Q30 = extract_percentage(
      lines, "Q30 bases:", 1
    ),

    Read2_Q30 = extract_percentage(
      lines, "Q30 bases:", 2
    ),

    DuplicationRatePercent = extract_colon_number(
      lines, "Duplication rate:"
    ),

    HostMouseClassifiedSequences = extract_start_number(
      contam, "sequences classified"
    ),

    HostMouseUnclassifiedSequences = extract_start_number(
      contam, "sequences unclassified"
    )
  )
})

# 5. Combine results
qc_summary <- do.call(rbind, results)

# 6. Calculate read retention
qc_summary$ReadRetentionPercent <- round(
  qc_summary$FilteredReadPairs /
    qc_summary$RawReadPairs * 100,
  3
)

# 7. Validate extracted data
if (nrow(qc_summary) != 10) {
  stop("Expected 10 samples in QC summary.")
}

if (anyNA(qc_summary)) {
  stop("Missing QC values detected. Check source log files.")
}

if (any(qc_summary$RawReadPairs <= 0) ||
    any(qc_summary$FilteredReadPairs < 0)) {
  stop("Invalid read counts detected.")
}

# 8. Display results
cat("\n===== SOUTH AFRICA QC COMPARISON =====\n")

print(
  qc_summary,
  row.names = FALSE
)

# 9. Save results
output_file <- file.path(
  OUT,
  "sample_QC_comparison.csv"
)

write.csv(
  qc_summary,
  output_file,
  row.names = FALSE
)

cat("\nQC comparison saved to:", output_file, "\n")
