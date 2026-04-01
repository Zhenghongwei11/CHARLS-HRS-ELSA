suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(grid)
})

source("scripts/figures/theme_publication.R")

dir.create("plots/publication", recursive = TRUE, showWarnings = FALSE)
dir.create("plots/publication/png", recursive = TRUE, showWarnings = FALSE)

df <- read_tsv("results/descriptives/cohort_flow_w2w3.tsv", show_col_types = FALSE) %>%
  transmute(
    cohort,
    `Age eligible (50+)` = n_age_eligible,
    `Baseline intact` = n_baseline_intact,
    `Exposure observed` = n_baseline_intact_nonmissing_exposure,
    `Analyzable` = n_analyzable
  ) %>%
  pivot_longer(-cohort, names_to = "step", values_to = "n") %>%
  mutate(step = factor(step, levels = c("Age eligible (50+)", "Baseline intact", "Exposure observed", "Analyzable"))) %>%
  mutate(
    x = as.integer(step),
    y = 0,
    label = paste0(step, "\n", "n=", format(n, big.mark = ","))
  )

arrow_df <- df %>%
  group_by(cohort) %>%
  arrange(x) %>%
  filter(x < max(x)) %>%
  transmute(cohort, x = x, xend = x + 1, y = y, yend = y)

p <- ggplot() +
  geom_segment(
    data = arrow_df,
    aes(x = x + 0.33, xend = xend - 0.33, y = y, yend = yend),
    linewidth = 0.4,
    color = "gray30",
    arrow = arrow(length = unit(2.0, "mm"), type = "closed")
  ) +
  geom_label(
    data = df,
    aes(x = x, y = y, label = label),
    size = 3.0,
    linewidth = 0.25,
    label.r = unit(0.12, "lines"),
    label.padding = unit(0.14, "lines"),
    fill = "white",
    color = "black"
  ) +
  facet_wrap(~cohort, ncol = 1) +
  scale_x_continuous(limits = c(0.5, 4.5), expand = expansion(mult = c(0.06, 0.06))) +
  scale_y_continuous(limits = c(-0.6, 0.6)) +
  coord_cartesian(clip = "off") +
  labs(
    title = "Analytic sample flow (Wave 2 baseline to Wave 3 follow-up)"
  ) +
  theme_void(base_size = 11) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.margin = margin(10, 30, 10, 30)
  )

ggsave("plots/publication/figure1_cohort_flow_w2w3.pdf", p, width = 7.8, height = 6.6, device = cairo_pdf)
ggsave("plots/publication/png/figure1_cohort_flow_w2w3.png", p, width = 7.8, height = 6.6, dpi = 300, bg = "white")

cat("Wrote:\n- plots/publication/figure1_cohort_flow_w2w3.pdf\n- plots/publication/png/figure1_cohort_flow_w2w3.png\n")
