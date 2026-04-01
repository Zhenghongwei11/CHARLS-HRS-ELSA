suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

label_exposure <- function(exposure_def, exposure_level) {
  if (exposure_def == "iso_cat" && exposure_level == "1") return("Score 1 vs 0")
  if (exposure_def == "iso_cat" && exposure_level == "2") return("Score 2 vs 0")
  if (exposure_def == "iso_any") return("Any isolation (≥1 vs 0)")
  if (exposure_def == "iso_high") return("High isolation (2 vs 0)")
  if (exposure_def == "iso_score_trend") return("Trend (per 1 point)")
  if (exposure_def == "component" && exposure_level == "living_alone") return("Living alone")
  if (exposure_def == "component" && exposure_level == "lonely_any") return("Lonely (any)")
  paste0(exposure_def, ":", exposure_level)
}

df <- read_tsv("results/sensitivity/exposure_definition_sensitivity.tsv", show_col_types = FALSE) %>%
  mutate(
    cohort = factor(cohort, levels = c("CHARLS", "HRS", "ELSA")),
    exposure_label = mapply(label_exposure, exposure_def, exposure_level),
    exposure_label = factor(
      exposure_label,
      levels = c(
        "Score 1 vs 0",
        "Score 2 vs 0",
        "Any isolation (≥1 vs 0)",
        "High isolation (2 vs 0)",
        "Trend (per 1 point)",
        "Living alone",
        "Lonely (any)"
      )
    )
  ) %>%
  arrange(cohort, exposure_label)

p <- ggplot(df, aes(x = or, y = exposure_label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray40") +
  geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0.18, linewidth = 0.7, color = "#2C3E50", orientation = "y") +
  geom_point(size = 2.6, color = "#2C3E50") +
  scale_x_log10() +
  facet_wrap(~cohort, ncol = 3) +
  labs(
    x = "Odds ratio (log scale)",
    y = NULL,
    title = "Sensitivity: alternate exposure definitions",
    subtitle = "Cohort-specific adjusted models; aligned recoding of isolation constructs"
  ) +
  theme_publication()

ggsave("plots/publication/figureS2_exposure_definition_sensitivity.pdf", p, width = 11.5, height = 4.4, device = cairo_pdf)
ggsave("plots/publication/png/figureS2_exposure_definition_sensitivity.png", p, width = 11.5, height = 4.4, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figureS2_exposure_definition_sensitivity.pdf\n- plots/publication/png/figureS2_exposure_definition_sensitivity.png\n")
