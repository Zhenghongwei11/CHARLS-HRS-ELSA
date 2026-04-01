suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(readr)
  library(survey)
})

# Placebo-time falsification:
# - Use follow-up (wave 3) isolation to "predict" baseline (wave 2) functional limitation.
# - Non-null associations are consistent with reverse causation / time-order entanglement and
#   motivate the baseline-intact incident design for the main claim.

out_dir <- "results/sensitivity"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean_num <- function(x) {
  x <- as.numeric(x)
  x[x < 0] <- NA_real_
  x
}

bin_lonely_charls <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x >= 2, 1, 0))
}

bin_lonely_01 <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x == 1, 1, 0))
}

bin_living_alone <- function(hhres) {
  hhres <- clean_num(hhres)
  ifelse(is.na(hhres), NA_real_, ifelse(hhres == 1, 1, 0))
}

bin_any_lim <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x > 0, 1, 0))
}

extract_or <- function(mod, term) {
  cf <- coef(mod)
  if (!term %in% names(cf)) {
    return(tibble(term = term, log_or = NA_real_, se = NA_real_))
  }
  v <- vcov(mod)
  se <- if (term %in% rownames(v)) sqrt(v[term, term]) else NA_real_
  tibble(term = term, log_or = unname(cf[term]), se = se)
}

read_charls <- function(path) {
  vars <- c(
    "ID", "ragender", "r2agey", "r2wtrespl",
    "h2hhres", "r2flonel", "r2adlab_c", "r2iadla",
    "h3hhres", "r3flonel"
  )
  df <- read_dta(path, col_select = all_of(vars)) %>% as_tibble()

  df %>%
    transmute(
      cohort = "CHARLS",
      id = as.character(ID),
      age = clean_num(r2agey),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2wtrespl),
      strata = NA_real_,
      clust = NA_real_,
      # Baseline function (wave 2)
      adl0 = bin_any_lim(r2adlab_c),
      iadl0 = bin_any_lim(r2iadla),
      baseline_any_lim = ifelse(adl0 == 1 | iadl0 == 1, 1, ifelse(is.na(adl0) & is.na(iadl0), NA_real_, 0)),
      # Follow-up exposure (wave 3)
      living_alone_w3 = bin_living_alone(h3hhres),
      lonely_w3 = bin_lonely_charls(r3flonel)
    )
}

read_elsa <- function(path) {
  vars <- c(
    "idauniq", "ragender", "r2agey", "r2lwtresp", "r2strat", "r2clust",
    "h2hhres", "r2flone", "r2adla", "r2iadla",
    "h3hhres", "r3flone"
  )
  df <- read_dta(path, col_select = all_of(vars)) %>% as_tibble()

  df %>%
    transmute(
      cohort = "ELSA",
      id = as.character(idauniq),
      age = clean_num(r2agey),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2lwtresp),
      strata = clean_num(r2strat),
      clust = clean_num(r2clust),
      adl0 = bin_any_lim(r2adla),
      iadl0 = bin_any_lim(r2iadla),
      baseline_any_lim = ifelse(adl0 == 1 | iadl0 == 1, 1, ifelse(is.na(adl0) & is.na(iadl0), NA_real_, 0)),
      living_alone_w3 = bin_living_alone(h3hhres),
      lonely_w3 = bin_lonely_01(r3flone)
    )
}

read_hrs <- function(path) {
  vars <- c(
    "hhidpn", "ragender", "r2agey_m", "r2wtresp", "raestrat",
    "h2hhres", "r2flone", "r2adl5a", "r2iadl5a",
    "h3hhres", "r3flone"
  )
  df <- read_dta(path, col_select = all_of(vars)) %>% as_tibble()

  df %>%
    transmute(
      cohort = "HRS",
      id = as.character(hhidpn),
      age = clean_num(r2agey_m),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2wtresp),
      strata = clean_num(raestrat),
      clust = NA_real_,
      adl0 = bin_any_lim(r2adl5a),
      iadl0 = bin_any_lim(r2iadl5a),
      baseline_any_lim = ifelse(adl0 == 1 | iadl0 == 1, 1, ifelse(is.na(adl0) & is.na(iadl0), NA_real_, 0)),
      living_alone_w3 = bin_living_alone(h3hhres),
      lonely_w3 = bin_lonely_01(r3flone)
    )
}

fit_placebo <- function(df) {
  cohort_name <- unique(df$cohort)
  if (length(cohort_name) != 1) stop("Expected single cohort in fit_placebo.")
  cohort_name <- cohort_name[[1]]

  df2 <- df %>%
    filter(!is.na(age) & age >= 50) %>%
    mutate(
      iso_w3_score = living_alone_w3 + lonely_w3,
      iso_w3_cat = factor(iso_w3_score, levels = c(0, 1, 2), labels = c("0", "1", "2"))
    ) %>%
    filter(!is.na(baseline_any_lim), !is.na(iso_w3_cat), !is.na(w))

  if (cohort_name == "ELSA") {
    df2 <- df2 %>% filter(!is.na(strata), !is.na(clust))
    des <- svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df2, nest = TRUE)
  } else if (cohort_name == "HRS") {
    df2 <- df2 %>% filter(!is.na(strata))
    des <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df2, nest = TRUE)
  } else {
    des <- svydesign(ids = ~1, weights = ~w, data = df2)
  }

  m <- svyglm(baseline_any_lim ~ iso_w3_cat + age + female, design = des, family = quasibinomial())

  bind_rows(
    extract_or(m, "iso_w3_cat1"),
    extract_or(m, "iso_w3_cat2")
  ) %>%
    mutate(
      cohort = cohort_name,
      outcome = "baseline_any_lim_w2",
      exposure = "iso_score_w3",
      model = "placebo_time_age_sex",
      n = nrow(df2),
      or = exp(log_or),
      ci_low = exp(log_or - 1.96 * se),
      ci_high = exp(log_or + 1.96 * se)
    ) %>%
    select(cohort, outcome, exposure, model, term, n, log_or, se, or, ci_low, ci_high)
}

charls <- read_charls("data/interim/extracted/charls/H_CHARLS_D_Data.dta")
elsa <- read_elsa("data/interim/extracted/elsa/gh_elsa_h.dta")
hrs <- read_hrs("data/interim/extracted/hrs/randhrs1992_2022v1.dta")

out <- bind_rows(
  fit_placebo(charls),
  fit_placebo(hrs),
  fit_placebo(elsa)
)

write_tsv(out, file.path(out_dir, "placebo_time_falsification.tsv"))
cat("Wrote: results/sensitivity/placebo_time_falsification.tsv\n")

