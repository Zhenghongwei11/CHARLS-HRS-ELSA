suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

df <- read_tsv("results/effect_sizes/model2_iso2c_by_cohort.tsv", show_col_types = FALSE) %>%
  filter(term %in% c("iso_cat1", "iso_cat2")) %>%
  mutate(
    contrast = dplyr::case_when(
      term == "iso_cat1" ~ "Isolation score 1 vs 0",
      term == "iso_cat2" ~ "Isolation score 2 vs 0",
      TRUE ~ term
    ),
    cohort = factor(cohort, levels = c("CHARLS", "HRS", "ELSA"))
  )

p <- ggplot(df, aes(x = or, y = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.18, linewidth = 0.7, color = "#2C3E50", orientation = "y") +
  geom_point(size = 2.6, color = "#2C3E50") +
  scale_x_log10() +
  facet_wrap(~contrast, ncol = 2) +
  labs(
    x = "Odds ratio (log scale)",
    y = NULL,
    title = "Adjusted association with incident functional decline (Wave 2 to Wave 3)",
    subtitle = "Cohort-specific survey-aware models; baseline-intact sample"
  ) +
  theme_publication()

ggsave("plots/publication/figure2_model2_effects_iso2c.pdf", p, width = 9.5, height = 4.2, device = cairo_pdf)
ggsave("plots/publication/png/figure2_model2_effects_iso2c.png", p, width = 9.5, height = 4.2, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figure2_model2_effects_iso2c.pdf\n- plots/publication/png/figure2_model2_effects_iso2c.png\n")
