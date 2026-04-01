suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

df <- read_tsv("results/effect_sizes/meta_iso2c_heterogeneity.tsv", show_col_types = FALSE) %>%
  filter(term %in% c("iso_cat1", "iso_cat2")) %>%
  mutate(
    contrast = dplyr::case_when(
      term == "iso_cat1" ~ "Isolation score 1 vs 0",
      term == "iso_cat2" ~ "Isolation score 2 vs 0",
      TRUE ~ term
    ),
    label = paste0(
      "I\u00B2=", sprintf("%.0f", I2), "%; ",
      "Q p=", formatC(Q_p, format = "f", digits = 3)
    )
  )

p <- ggplot(df, aes(x = random_or, y = contrast)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_errorbar(aes(xmin = random_ci_low, xmax = random_ci_high), width = 0.18, linewidth = 0.7, color = "#2C3E50", orientation = "y") +
  geom_point(size = 2.8, color = "#2C3E50") +
  geom_text(aes(x = random_ci_high, label = label), hjust = -0.05, size = 3) +
  scale_x_log10() +
  coord_cartesian(clip = "off") +
  labs(
    x = "Pooled odds ratio (random effects; log scale)",
    y = NULL,
    title = "Heterogeneity evidence across cohorts",
    subtitle = "Random-effects summary of cohort-specific adjusted models"
  ) +
  theme_publication() +
  theme(plot.margin = margin(5.5, 60, 5.5, 5.5))

ggsave("plots/publication/figure4_meta_heterogeneity.pdf", p, width = 9.5, height = 3.6, device = cairo_pdf)
ggsave("plots/publication/png/figure4_meta_heterogeneity.png", p, width = 9.5, height = 3.6, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figure4_meta_heterogeneity.pdf\n- plots/publication/png/figure4_meta_heterogeneity.png\n")
