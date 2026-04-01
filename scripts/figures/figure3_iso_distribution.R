suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

df <- read_tsv("results/descriptives/weighted_iso_score_distribution.tsv", show_col_types = FALSE) %>%
  mutate(
    cohort = factor(cohort, levels = c("CHARLS", "HRS", "ELSA")),
    sample_type = factor(sample_type, levels = c("overall", "baseline_intact")),
    iso_score = factor(iso_score, levels = c(0, 1, 2), labels = c("Score 0", "Score 1", "Score 2"))
  )

panel_titles <- c(
  overall = "Overall eligible sample",
  baseline_intact = "Baseline functionally intact sample"
)

p <- ggplot(df, aes(x = cohort, y = prop, fill = iso_score)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  geom_text(
    aes(label = scales::percent(prop, accuracy = 1)),
    position = position_stack(vjust = 0.5),
    size = 3,
    color = "white"
  ) +
  facet_wrap(~sample_type, ncol = 2, labeller = as_labeller(panel_titles)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0, 0.02))) +
  scale_fill_manual(values = c("Score 0" = "#2C3E50", "Score 1" = "#4F81BD", "Score 2" = "#C0504D")) +
  labs(
    x = NULL,
    y = "Weighted proportion",
    fill = NULL,
    title = "Baseline isolation/loneliness proxy distribution by cohort",
    subtitle = "Weighted proportions; three-level isolation score (0/1/2)"
  ) +
  theme_publication() +
  theme(legend.position = "bottom")

ggsave("plots/publication/figure3_iso_distribution.pdf", p, width = 9.5, height = 4.2, device = cairo_pdf)
ggsave("plots/publication/png/figure3_iso_distribution.png", p, width = 9.5, height = 4.2, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figure3_iso_distribution.pdf\n- plots/publication/png/figure3_iso_distribution.png\n")
