suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(readr)
  library(survey)
  library(tidyr)
})

# Table 1: Weighted baseline characteristics for the Model 2 analyzable sample (wave2 -> wave3).

AGE_CUTOFF <- 50

dir.create("results/descriptives", recursive = TRUE, showWarnings = FALSE)
dir.create("results/submission_tables", recursive = TRUE, showWarnings = FALSE)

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
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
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
  list(df = df, design = des)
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
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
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
  list(df = df, design = des)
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
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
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
  list(df = df, design = des)
}

restrict_analyzable <- function(df) {
  df %>%
    mutate(iso_score = living_alone + lonely_any) %>%
    filter(
      baseline_intact == 1,
      !is.na(living_alone),
      !is.na(lonely_any),
      !is.na(incident_decline),
      !is.na(educ3),
      !is.na(wealth_tertile),
      !is.na(mm_count),
      !is.na(female)
    )
}

fmt_pct <- function(p) {
  paste0(sprintf("%.1f", 100 * p), "%")
}

make_design_for_cohort <- function(df, cohort_name) {
  if (cohort_name == "ELSA") {
    svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df, nest = TRUE)
  } else if (cohort_name == "HRS") {
    svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df, nest = TRUE)
  } else {
    svydesign(ids = ~1, weights = ~w, data = df)
  }
}

summarize_one <- function(df, cohort_name) {
  df <- restrict_analyzable(df)
  design <- make_design_for_cohort(df, cohort_name)

  # Design updates above are used to restrict to the analyzable sample.
  n_unw <- nrow(df)

  age_mean <- as.numeric(svymean(~age, design = design, na.rm = TRUE)[1])
  age_sd <- sqrt(as.numeric(svyvar(~age, design = design, na.rm = TRUE)[1]))

  mm_mean <- as.numeric(svymean(~mm_count, design = design, na.rm = TRUE)[1])
  mm_sd <- sqrt(as.numeric(svyvar(~mm_count, design = design, na.rm = TRUE)[1]))

  out <- tibble(
    cohort = cohort_name,
    n_unweighted = n_unw,
    age_mean = age_mean,
    age_sd = age_sd,
    female = as.numeric(svymean(~female, design = design, na.rm = TRUE)[1]),
    educ_low = as.numeric(svymean(~I(as.numeric(educ3 == 1)), design = design, na.rm = TRUE)[1]),
    educ_mid = as.numeric(svymean(~I(as.numeric(educ3 == 2)), design = design, na.rm = TRUE)[1]),
    educ_high = as.numeric(svymean(~I(as.numeric(educ3 == 3)), design = design, na.rm = TRUE)[1]),
    wealth_t1 = as.numeric(svymean(~I(as.numeric(wealth_tertile == 1)), design = design, na.rm = TRUE)[1]),
    wealth_t2 = as.numeric(svymean(~I(as.numeric(wealth_tertile == 2)), design = design, na.rm = TRUE)[1]),
    wealth_t3 = as.numeric(svymean(~I(as.numeric(wealth_tertile == 3)), design = design, na.rm = TRUE)[1]),
    mm_mean = mm_mean,
    mm_sd = mm_sd,
    living_alone = as.numeric(svymean(~living_alone, design = design, na.rm = TRUE)[1]),
    lonely_any = as.numeric(svymean(~lonely_any, design = design, na.rm = TRUE)[1]),
    iso0 = as.numeric(svymean(~I(as.numeric(iso_score == 0)), design = design, na.rm = TRUE)[1]),
    iso1 = as.numeric(svymean(~I(as.numeric(iso_score == 1)), design = design, na.rm = TRUE)[1]),
    iso2 = as.numeric(svymean(~I(as.numeric(iso_score == 2)), design = design, na.rm = TRUE)[1]),
    incident = as.numeric(svymean(~incident_decline, design = design, na.rm = TRUE)[1])
  )
  out
}

charls <- build_charls()
elsa <- build_elsa()
hrs <- build_hrs()

tbl <- bind_rows(
  summarize_one(charls$df, "CHARLS"),
  summarize_one(hrs$df, "HRS"),
  summarize_one(elsa$df, "ELSA")
)

write_tsv(tbl, "results/descriptives/weighted_baseline.tsv")

fmt_col <- function(cohort, n) paste0(cohort, " (n=", format(n, big.mark = ","), ")")

wide <- tibble(
  Characteristic = c(
    "Age, years",
    "Female",
    "Education: low",
    "Education: mid",
    "Education: high",
    "Wealth tertile: 1 (lowest)",
    "Wealth tertile: 2",
    "Wealth tertile: 3 (highest)",
    "Multimorbidity count (0-7)",
    "Living alone",
    "Lonely (any)",
    "Isolation score: 0",
    "Isolation score: 1",
    "Isolation score: 2",
    "Incident functional decline at follow-up"
  )
)

for (cohort_name in c("CHARLS", "HRS", "ELSA")) {
  r <- tbl %>% filter(cohort == cohort_name) %>% slice(1)
  colname <- fmt_col(cohort_name, r$n_unweighted)
  wide[[colname]] <- c(
    paste0(sprintf("%.1f", r$age_mean), " (", sprintf("%.1f", r$age_sd), ")"),
    fmt_pct(r$female),
    fmt_pct(r$educ_low),
    fmt_pct(r$educ_mid),
    fmt_pct(r$educ_high),
    fmt_pct(r$wealth_t1),
    fmt_pct(r$wealth_t2),
    fmt_pct(r$wealth_t3),
    paste0(sprintf("%.2f", r$mm_mean), " (", sprintf("%.2f", r$mm_sd), ")"),
    fmt_pct(r$living_alone),
    fmt_pct(r$lonely_any),
    fmt_pct(r$iso0),
    fmt_pct(r$iso1),
    fmt_pct(r$iso2),
    fmt_pct(r$incident)
  )
}

write_tsv(wide, "results/submission_tables/Table_1_baseline_characteristics.tsv")

cat("Wrote:\n- results/descriptives/weighted_baseline.tsv\n- results/submission_tables/Table_1_baseline_characteristics.tsv\n")
