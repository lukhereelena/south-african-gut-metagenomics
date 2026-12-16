.libPaths(c("~/R/library", .libPaths()))

library(ggplot2)

input_file <- "data/processed/merged_Counts+PWY.txt"

pwy <- read.delim(input_file, check.names = FALSE)

samples <- grep("^SRR", names(pwy), value = TRUE)

target <- subset(
  pwy,
  Tier5 %in% c("map00650", "map00640")
)

plot_data <- data.frame(
  Sample = rep(samples, times = nrow(target)),
  Pathway = rep(target$Tier3, each = length(samples)),
  Score = as.numeric(
    unlist(target[, samples], use.names = FALSE)
  )
)

p <- ggplot(
  plot_data,
  aes(x = Sample, y = Score, fill = Pathway)
) +
  geom_col(position = "dodge") +
  labs(
    title = "Inferred Butanoate and Propanoate Pathway Profiles",
    subtitle = "Ten South African gut metagenomic samples",
    x = "Sample",
    y = "Inferred pathway abundance score",
    fill = "Pathway"
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

ggsave(
  "figures/functional/scfa_pathway_profiles.png",
  p,
  width = 10,
  height = 6,
  dpi = 300
)

cat("SCFA pathway plot saved.\n")
