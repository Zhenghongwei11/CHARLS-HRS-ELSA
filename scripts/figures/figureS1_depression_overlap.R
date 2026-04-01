suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

df <- read_tsv("results/sensitivity/depression_overlap_sensitivity.tsv", show_col_types = FALSE) %>%
  filter(term %in% c("iso_cat1", "iso_cat2")) %>%
  mutate(
    cohort = factor(cohort, levels = c("CHARLS", "HRS", "ELSA")),
    contrast = dplyr::case_when(
      term == "iso_cat1" ~ "Isolation score 1 vs 0",
      term == "iso_cat2" ~ "Isolation score 2 vs 0",
      TRUE ~ term
    ),
    model = factor(
      model,
      levels = c("add_cesd_total", "add_cesd_minus_lonely"),
      labels = c("Adjust CESD total", "Adjust CESD minus lonely item")
    )
  )

p <- ggplot(df, aes(x = or, y = cohort, color = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.18, linewidth = 0.7, position = position_dodge(width = 0.55), orientation = "y") +
  geom_point(size = 2.6, position = position_dodge(width = 0.55)) +
  scale_x_log10() +
  facet_wrap(~contrast, ncol = 2) +
  scale_color_manual(values = c("Adjust CESD total" = "#2C3E50", "Adjust CESD minus lonely item" = "#C0504D")) +
  labs(
    x = "Odds ratio (log scale)",
    y = NULL,
    color = NULL,
    title = "Sensitivity: depressive-symptom adjustment (construct overlap)",
    subtitle = "Adjusted association with incident functional decline under two CESD strategies"
  ) +
  theme_publication() +
  theme(legend.position = "bottom")

ggsave("plots/publication/figureS1_depression_overlap.pdf", p, width = 9.5, height = 4.2, device = cairo_pdf)
ggsave("plots/publication/png/figureS1_depression_overlap.png", p, width = 9.5, height = 4.2, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figureS1_depression_overlap.pdf\n- plots/publication/png/figureS1_depression_overlap.png\n")
