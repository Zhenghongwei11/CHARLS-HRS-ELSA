suppressPackageStartupMessages({
  library(ggplot2)
})

theme_publication <- function(base_size = 11, base_family = "Arial") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      plot.title.position = "plot",
      plot.title = element_text(face = "bold", hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      axis.title.x = element_text(size = base_size),
      axis.title.y = element_text(size = base_size),
      axis.text = element_text(color = "black"),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold"),
      legend.key = element_blank(),
      legend.background = element_blank()
    )
}
