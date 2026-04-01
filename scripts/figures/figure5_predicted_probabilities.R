suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

df <- read_tsv("results/absolute_risk/predicted_probabilities_iso_score.tsv", show_col_types = FALSE) %>%
  mutate(
    cohort = factor(cohort, levels = c("CHARLS", "HRS", "ELSA")),
    iso_score = factor(iso_score, levels = c(0, 1, 2), labels = c("Score 0", "Score 1", "Score 2"))
  )

p <- ggplot(df, aes(x = iso_score, y = pred, group = 1)) +
  geom_point(size = 2.6, color = "#2C3E50") +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0.16, linewidth = 0.7, color = "#2C3E50") +
  geom_line(linewidth = 0.5, color = "#2C3E50") +
  facet_wrap(~cohort, ncol = 3) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.05))) +
  labs(
    x = NULL,
    y = "Predicted probability of incident functional decline",
    title = "Absolute risk by isolation score (within cohort)",
    subtitle = "Model-based standardization (survey-weighted); baseline-intact sample"
  ) +
  theme_publication()

ggsave("plots/publication/figure5_predicted_probabilities.pdf", p, width = 11.5, height = 3.9, device = cairo_pdf)
ggsave("plots/publication/png/figure5_predicted_probabilities.png", p, width = 11.5, height = 3.9, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figure5_predicted_probabilities.pdf\n- plots/publication/png/figure5_predicted_probabilities.png\n")
