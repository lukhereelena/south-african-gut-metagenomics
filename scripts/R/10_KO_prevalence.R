.libPaths(c("~/R/library", .libPaths()))

library(ggplot2)

input_file <- "results/tables/KO_abundance_summary.csv"

output_dir <- "figures/functional"

ko <- read.csv(input_file, check.names = FALSE)

# Count KOs by number of samples in which they were detected
prevalence <- as.data.frame(
  table(ko$DetectedSamples)
)

names(prevalence) <- c("SamplesDetected", "NumberOfKOs")

prevalence$SamplesDetected <- as.integer(
  as.character(prevalence$SamplesDetected)
)

prevalence$NumberOfKOs <- as.integer(
  prevalence$NumberOfKOs
)

# Plot prevalence distribution
p <- ggplot(
  prevalence,
  aes(x = SamplesDetected, y = NumberOfKOs)
) +
  geom_col(fill = "steelblue") +
  scale_x_continuous(
    breaks = 1:10
  ) +
  labs(
    title = "Prevalence of KEGG Orthology Features",
    subtitle = "Distribution across 10 South African gut metagenomic samples",
    x = "Number of samples in which KO was detected",
    y = "Number of KO features"
  ) +
  theme_classic(base_size = 12)

ggsave(
  file.path(output_dir, "KO_prevalence_distribution.png"),
  p,
  width = 8,
  height = 5,
  dpi = 300
)

write.csv(
  prevalence,
  "results/tables/KO_prevalence_distribution.csv",
  row.names = FALSE
)

print(p)

cat("\nKO prevalence plot and data saved.\n")
