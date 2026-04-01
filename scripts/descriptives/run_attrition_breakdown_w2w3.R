suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(readr)
  library(survey)
})

# Attrition / missingness breakdown aligned to the Model 2 analytic pipeline (wave2 -> wave3).
# Output is designed for a Supplementary table (hierarchical exclusions).

AGE_CUTOFF <- 50

dir.create("results/missingness", recursive = TRUE, showWarnings = FALSE)

clean_num <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[x < 0] <- NA_real_
  x
}

bin01 <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x == 1, 1, 0))
}

bin_any_lim <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x > 0, 1, 0))
}

bin_living_alone <- function(hhres) {
  hhres <- clean_num(hhres)
  ifelse(is.na(hhres), NA_real_, ifelse(hhres == 1, 1, 0))
}

bin_lonely_charls <- function(x) {
  x <- clean_num(x)
  ifelse(is.na(x), NA_real_, ifelse(x >= 2, 1, 0))
}

harmonize_educ3_charls <- function(raeducl) {
  x <- clean_num(raeducl)
  ifelse(
    is.na(x),
    NA_real_,
    dplyr::case_when(
      x %in% c(0, 1) ~ 1,
      x == 2 ~ 2,
      x == 3 ~ 3,
      TRUE ~ NA_real_
    )
  )
}

harmonize_educ3_elsa <- function(raeducl) {
  x <- clean_num(raeducl)
  ifelse(
    is.na(x),
    NA_real_,
    dplyr::case_when(
      x == 1 ~ 1,
      x == 2 ~ 2,
      x == 3 ~ 3,
      TRUE ~ NA_real_
    )
  )
}

harmonize_educ3_hrs <- function(raeduc) {
  x <- clean_num(raeduc)
  ifelse(
    is.na(x),
    NA_real_,
    dplyr::case_when(
      x %in% c(1, 2) ~ 1,
      x %in% c(3, 4) ~ 2,
      x == 5 ~ 3,
      TRUE ~ NA_real_
    )
  )
}

multimorbidity_count <- function(...) {
  mats <- lapply(list(...), bin01)
  m <- do.call(cbind, mats)
  nonmiss <- rowSums(!is.na(m))
  cnt <- rowSums(m, na.rm = TRUE)
  ifelse(nonmiss >= 5, cnt, NA_real_)
}

make_outcome <- function(adl0, iadl0, adl1, iadl1) {
  baseline_intact <- ifelse(adl0 == 0 & iadl0 == 0, 1, ifelse(is.na(adl0) | is.na(iadl0), NA_real_, 0))
  followup_any_lim <- ifelse(adl1 == 1 | iadl1 == 1, 1, ifelse(is.na(adl1) & is.na(iadl1), NA_real_, 0))
  incident <- ifelse(baseline_intact == 1, followup_any_lim, NA_real_)
  list(baseline_intact = baseline_intact, incident = incident)
}

compute_weighted_wealth_tertiles <- function(df, design) {
  q <- tryCatch(
    as.numeric(svyquantile(~wealth, design = design, quantiles = c(1 / 3, 2 / 3), na.rm = TRUE)),
    error = function(e) NULL
  )
  if (is.null(q) || any(!is.finite(q))) {
    q <- as.numeric(stats::quantile(df$wealth, probs = c(1 / 3, 2 / 3), na.rm = TRUE, type = 7))
  }
  cut(
    df$wealth,
    breaks = c(-Inf, q[1], q[2], Inf),
    labels = c(1, 2, 3),
    include.lowest = TRUE
  ) %>% as.numeric()
}

build_charls <- function() {
  vars <- c(
    "ID", "ragender", "r2agey", "h2hhres", "r2flonel",
    "raeducl", "hh2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adlab_c", "r3adlab_c", "r2iadla", "r3iadla",
    "r2wtrespl"
  )
  raw <- read_dta("data/interim/extracted/charls/H_CHARLS_D_Data.dta", col_select = all_of(vars)) %>% as_tibble()
  df <- raw %>%
    transmute(
      cohort = "CHARLS",
      age = clean_num(r2agey),
      w = clean_num(r2wtrespl),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin_lonely_charls(r2flonel),
      educ3 = harmonize_educ3_charls(raeducl),
      wealth = clean_num(hh2atotb),
      mm_count = multimorbidity_count(r2hibpe, r2diabe, r2cancre, r2lunge, r2hearte, r2stroke, r2arthre),
      adl0 = bin_any_lim(r2adlab_c),
      adl1 = bin_any_lim(r3adlab_c),
      iadl0 = bin_any_lim(r2iadla),
      iadl1 = bin_any_lim(r3iadla)
    )
  out <- make_outcome(df$adl0, df$iadl0, df$adl1, df$iadl1)
  df$baseline_intact <- out$baseline_intact
  df$incident_decline <- out$incident
  df <- df %>% filter(!is.na(age) & age >= AGE_CUTOFF, !is.na(w))
  des <- svydesign(ids = ~1, weights = ~w, data = df)
  df$wealth_tertile <- compute_weighted_wealth_tertiles(df, des)
  df
}

build_elsa <- function() {
  vars <- c(
    "idauniq", "ragender", "r2agey", "h2hhres", "r2flone",
    "raeducl", "h2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adla", "r3adla", "r2iadla", "r3iadla",
    "r2lwtresp", "r2strat", "r2clust"
  )
  raw <- read_dta("data/interim/extracted/elsa/gh_elsa_h.dta", col_select = all_of(vars)) %>% as_tibble()
  df <- raw %>%
    transmute(
      cohort = "ELSA",
      age = clean_num(r2agey),
      w = clean_num(r2lwtresp),
      strata = clean_num(r2strat),
      clust = clean_num(r2clust),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin01(r2flone),
      educ3 = harmonize_educ3_elsa(raeducl),
      wealth = clean_num(h2atotb),
      mm_count = multimorbidity_count(r2hibpe, r2diabe, r2cancre, r2lunge, r2hearte, r2stroke, r2arthre),
      adl0 = bin_any_lim(r2adla),
      adl1 = bin_any_lim(r3adla),
      iadl0 = bin_any_lim(r2iadla),
      iadl1 = bin_any_lim(r3iadla)
    )
  out <- make_outcome(df$adl0, df$iadl0, df$adl1, df$iadl1)
  df$baseline_intact <- out$baseline_intact
  df$incident_decline <- out$incident
  df <- df %>% filter(!is.na(age) & age >= AGE_CUTOFF, !is.na(w), !is.na(strata), !is.na(clust))
  des <- svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df, nest = TRUE)
  df$wealth_tertile <- compute_weighted_wealth_tertiles(df, des)
  df
}

build_hrs <- function() {
  vars <- c(
    "hhidpn", "ragender", "r2agey_m", "h2hhres", "r2flone",
    "raeduc", "h2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adl5a", "r3adl5a", "r2iadl5a", "r3iadl5a",
    "r2wtresp", "raestrat"
  )
  raw <- read_dta("data/interim/extracted/hrs/randhrs1992_2022v1.dta", col_select = all_of(vars)) %>% as_tibble()
  df <- raw %>%
    transmute(
      cohort = "HRS",
      age = clean_num(r2agey_m),
      w = clean_num(r2wtresp),
      strata = clean_num(raestrat),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin01(r2flone),
      educ3 = harmonize_educ3_hrs(raeduc),
      wealth = clean_num(h2atotb),
      mm_count = multimorbidity_count(r2hibpe, r2diabe, r2cancre, r2lunge, r2hearte, r2stroke, r2arthre),
      adl0 = bin_any_lim(r2adl5a),
      adl1 = bin_any_lim(r3adl5a),
      iadl0 = bin_any_lim(r2iadl5a),
      iadl1 = bin_any_lim(r3iadl5a)
    )
  out <- make_outcome(df$adl0, df$iadl0, df$adl1, df$iadl1)
  df$baseline_intact <- out$baseline_intact
  df$incident_decline <- out$incident
  df <- df %>% filter(!is.na(age) & age >= AGE_CUTOFF, !is.na(w), !is.na(strata))
  des <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df, nest = TRUE)
  df$wealth_tertile <- compute_weighted_wealth_tertiles(df, des)
  df
}

attrition_one <- function(df, cohort_name) {
  n_age_eligible <- nrow(df)
  n_baseline_intact <- sum(df$baseline_intact == 1, na.rm = TRUE)

  df_intact <- df %>% filter(baseline_intact == 1)

  n_missing_exposure <- sum(is.na(df_intact$living_alone) | is.na(df_intact$lonely_any))
  n_exposure_ok <- sum(!is.na(df_intact$living_alone) & !is.na(df_intact$lonely_any))

  df_intact_exp <- df_intact %>% filter(!is.na(living_alone), !is.na(lonely_any))
  n_missing_outcome <- sum(is.na(df_intact_exp$incident_decline))
  n_outcome_ok <- sum(!is.na(df_intact_exp$incident_decline))

  df_intact_exp_out <- df_intact_exp %>% filter(!is.na(incident_decline))
  n_missing_covariates <- sum(is.na(df_intact_exp_out$educ3) | is.na(df_intact_exp_out$wealth_tertile) | is.na(df_intact_exp_out$mm_count))
  n_complete <- sum(!is.na(df_intact_exp_out$educ3) & !is.na(df_intact_exp_out$wealth_tertile) & !is.na(df_intact_exp_out$mm_count))

  tibble(
    cohort = cohort_name,
    n_age_eligible = n_age_eligible,
    n_baseline_intact = n_baseline_intact,
    n_missing_exposure = n_missing_exposure,
    n_exposure_ok = n_exposure_ok,
    n_missing_followup_outcome = n_missing_outcome,
    n_outcome_ok = n_outcome_ok,
    n_missing_covariates = n_missing_covariates,
    n_analyzable_complete_case = n_complete
  )
}

charls <- build_charls()
elsa <- build_elsa()
hrs <- build_hrs()

out <- bind_rows(
  attrition_one(charls, "CHARLS"),
  attrition_one(hrs, "HRS"),
  attrition_one(elsa, "ELSA")
)

write_tsv(out, "results/missingness/attrition_breakdown_w2w3.tsv")
cat("Wrote: results/missingness/attrition_breakdown_w2w3.tsv\n")

