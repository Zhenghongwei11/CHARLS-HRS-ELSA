suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

dir.create("results/effect_sizes", recursive = TRUE, showWarnings = FALSE)

in_path <- "results/effect_sizes/model2_iso2c_by_cohort.tsv"
out_path <- "results/effect_sizes/meta_iso2c_heterogeneity.tsv"

meta_dl <- function(df_term) {
  df_term <- df_term %>%
    filter(is.finite(log_or), is.finite(se), se > 0)

  k <- nrow(df_term)
  if (k < 2) {
    return(tibble(
      k = k,
      fixed_log_or = NA_real_, fixed_se = NA_real_, fixed_or = NA_real_, fixed_ci_low = NA_real_, fixed_ci_high = NA_real_,
      random_log_or = NA_real_, random_se = NA_real_, random_or = NA_real_, random_ci_low = NA_real_, random_ci_high = NA_real_,
      Q = NA_real_, Q_df = NA_real_, Q_p = NA_real_, I2 = NA_real_, tau2 = NA_real_
    ))
  }

  w <- 1 / (df_term$se^2)
  fixed_log_or <- sum(w * df_term$log_or) / sum(w)
  fixed_se <- sqrt(1 / sum(w))
  Q <- sum(w * (df_term$log_or - fixed_log_or)^2)
  Q_df <- k - 1
  Q_p <- pchisq(Q, df = Q_df, lower.tail = FALSE)

  c1 <- sum(w) - (sum(w^2) / sum(w))
  tau2 <- max(0, (Q - Q_df) / c1)

  w_star <- 1 / (df_term$se^2 + tau2)
  random_log_or <- sum(w_star * df_term$log_or) / sum(w_star)
  random_se <- sqrt(1 / sum(w_star))

  I2 <- if (Q <= 0) 0 else max(0, (Q - Q_df) / Q) * 100

  tibble(
    k = k,
    fixed_log_or = fixed_log_or,
    fixed_se = fixed_se,
    fixed_or = exp(fixed_log_or),
    fixed_ci_low = exp(fixed_log_or - 1.96 * fixed_se),
    fixed_ci_high = exp(fixed_log_or + 1.96 * fixed_se),
    random_log_or = random_log_or,
    random_se = random_se,
    random_or = exp(random_log_or),
    random_ci_low = exp(random_log_or - 1.96 * random_se),
    random_ci_high = exp(random_log_or + 1.96 * random_se),
    Q = Q,
    Q_df = Q_df,
    Q_p = Q_p,
    I2 = I2,
    tau2 = tau2
  )
}

df <- read_tsv(in_path, show_col_types = FALSE)

out <- df %>%
  group_by(term) %>%
  group_modify(~ meta_dl(.x)) %>%
  ungroup()

write_tsv(out, out_path)
cat("Wrote:", out_path, "\n")

