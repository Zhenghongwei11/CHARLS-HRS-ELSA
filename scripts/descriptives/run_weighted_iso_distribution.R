suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(survey)
  library(readr)
})

# Weighted baseline isolation-score distribution (Wave 2), aligned to the main analytic design.

AGE_CUTOFF <- 50
dir.create("results/descriptives", recursive = TRUE, showWarnings = FALSE)

clean_num <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[x < 0] <- NA_real_
  x
}

bin01 <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x == 1, 1, 0))
}

bin_living_alone <- function(hhres) {
  hhres <- clean_num(hhres)
  ifelse(is.na(hhres), NA_real_, ifelse(hhres == 1, 1, 0))
}

bin_lonely_charls <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x >= 2, 1, 0))
}

bin_any_lim <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x > 0, 1, 0))
}

make_baseline_intact <- function(adl0, iadl0) {
  ifelse(adl0 == 0 & iadl0 == 0, 1, ifelse(is.na(adl0) | is.na(iadl0), NA_real_, 0))
}

weighted_dist <- function(df, weight_var, cohort_name, sample_type) {
  df <- df %>% filter(!is.na(iso_score), !is.na(.data[[weight_var]]))
  des <- svydesign(ids = ~1, weights = as.formula(paste0("~", weight_var)), data = df)
  tab <- svytable(~iso_score, des)
  props <- prop.table(tab)
  out <- tibble(
    cohort = cohort_name,
    sample_type = sample_type,
    iso_score = as.numeric(names(props)),
    prop = as.numeric(props),
    n_unweighted = nrow(df)
  )
  out
}

charls <- {
  vars <- c("ID", "r2agey", "h2hhres", "r2flonel", "r2adlab_c", "r2iadla", "r2wtrespl")
  raw <- read_dta("data/interim/extracted/charls/H_CHARLS_D_Data.dta", col_select = all_of(vars)) %>% as_tibble()
  raw %>%
    transmute(
      age = clean_num(r2agey),
      w = clean_num(r2wtrespl),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin_lonely_charls(r2flonel),
      adl0 = bin_any_lim(r2adlab_c),
      iadl0 = bin_any_lim(r2iadla)
    ) %>%
    mutate(
      baseline_intact = make_baseline_intact(adl0, iadl0),
      iso_score = living_alone + lonely_any
    ) %>%
    filter(!is.na(age) & age >= AGE_CUTOFF)
}

elsa <- {
  vars <- c("idauniq", "r2agey", "h2hhres", "r2flone", "r2adla", "r2iadla", "r2lwtresp")
  raw <- read_dta("data/interim/extracted/elsa/gh_elsa_h.dta", col_select = all_of(vars)) %>% as_tibble()
  raw %>%
    transmute(
      age = clean_num(r2agey),
      w = clean_num(r2lwtresp),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin01(r2flone),
      adl0 = bin_any_lim(r2adla),
      iadl0 = bin_any_lim(r2iadla)
    ) %>%
    mutate(
      baseline_intact = make_baseline_intact(adl0, iadl0),
      iso_score = living_alone + lonely_any
    ) %>%
    filter(!is.na(age) & age >= AGE_CUTOFF)
}

hrs <- {
  vars <- c("hhidpn", "r2agey_m", "h2hhres", "r2flone", "r2adl5a", "r2iadl5a", "r2wtresp")
  raw <- read_dta("data/interim/extracted/hrs/randhrs1992_2022v1.dta", col_select = all_of(vars)) %>% as_tibble()
  raw %>%
    transmute(
      age = clean_num(r2agey_m),
      w = clean_num(r2wtresp),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin01(r2flone),
      adl0 = bin_any_lim(r2adl5a),
      iadl0 = bin_any_lim(r2iadl5a)
    ) %>%
    mutate(
      baseline_intact = make_baseline_intact(adl0, iadl0),
      iso_score = living_alone + lonely_any
    ) %>%
    filter(!is.na(age) & age >= AGE_CUTOFF)
}

out <- bind_rows(
  weighted_dist(charls, "w", "CHARLS", "overall"),
  weighted_dist(elsa, "w", "ELSA", "overall"),
  weighted_dist(hrs, "w", "HRS", "overall"),
  weighted_dist(charls %>% filter(baseline_intact == 1), "w", "CHARLS", "baseline_intact"),
  weighted_dist(elsa %>% filter(baseline_intact == 1), "w", "ELSA", "baseline_intact"),
  weighted_dist(hrs %>% filter(baseline_intact == 1), "w", "HRS", "baseline_intact")
)

write_tsv(out, "results/descriptives/weighted_iso_score_distribution.tsv")
cat("Wrote: results/descriptives/weighted_iso_score_distribution.tsv\n")

