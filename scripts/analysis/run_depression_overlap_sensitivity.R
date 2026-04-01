suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(survey)
  library(readr)
})

# Sensitivity: loneliness vs depressive symptoms overlap
# Goal: adjust for depressive symptoms while avoiding direct adjustment for the loneliness item itself.
#
# We run (cohort-specific, baseline-intact, wave2->wave3):
# - Model 2 + CESD total (over-adjustment check)
# - Model 2 + CESD-minus-lonely (preferred overlap-control)
#
# Outputs: `results/sensitivity/depression_overlap_sensitivity.tsv`

AGE_CUTOFF <- 50
dir.create("results/sensitivity", recursive = TRUE, showWarnings = FALSE)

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
  cut(df$wealth, breaks = c(-Inf, q[1], q[2], Inf), labels = c(1, 2, 3), include.lowest = TRUE) %>% as.numeric()
}

extract_or <- function(model, term) {
  cf <- coef(model)
  v <- vcov(model)
  if (!term %in% names(cf)) {
    return(tibble(term = term, log_or = NA_real_, se = NA_real_, or = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_))
  }
  log_or <- unname(cf[term])
  se <- sqrt(v[term, term])
  z <- log_or / se
  p <- 2 * pnorm(abs(z), lower.tail = FALSE)
  tibble(
    term = term,
    log_or = log_or,
    se = se,
    or = exp(log_or),
    ci_low = exp(log_or - 1.96 * se),
    ci_high = exp(log_or + 1.96 * se),
    p = p
  )
}

fit_models <- function(df_model, des_model, cohort_name) {
  # Base exposure coding (as in Model 2 script)
  df_model <- df_model %>%
    mutate(
      iso_score = living_alone + lonely_any,
      iso_cat = factor(iso_score, levels = c(0, 1, 2), labels = c("0", "1", "2")),
      wealth_tertile = factor(wealth_tertile, levels = c(1, 2, 3), labels = c("low", "mid", "high")),
      educ3 = factor(educ3, levels = c(1, 2, 3), labels = c("low", "mid", "high")),
      female = factor(female, levels = c(0, 1), labels = c("male", "female"))
    )

  # Rebuild design after mutate so factors are in design data
  if (cohort_name == "ELSA") {
    des_model <- svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else if (cohort_name == "HRS") {
    des_model <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else {
    des_model <- svydesign(ids = ~1, weights = ~w, data = df_model)
  }

  # Over-adjustment check: include CESD total (contains loneliness item)
  m_total <- svyglm(incident_decline ~ iso_cat + age + female + educ3 + wealth_tertile + mm_count + cesd_total, design = des_model, family = quasibinomial())

  # Preferred: include CESD-minus-lonely (removes direct item overlap)
  m_minus <- svyglm(incident_decline ~ iso_cat + age + female + educ3 + wealth_tertile + mm_count + cesd_minus_lonely, design = des_model, family = quasibinomial())

  bind_rows(
    extract_or(m_total, "iso_cat1") %>% mutate(model = "add_cesd_total", contrast = "1_vs_0"),
    extract_or(m_total, "iso_cat2") %>% mutate(model = "add_cesd_total", contrast = "2_vs_0"),
    extract_or(m_minus, "iso_cat1") %>% mutate(model = "add_cesd_minus_lonely", contrast = "1_vs_0"),
    extract_or(m_minus, "iso_cat2") %>% mutate(model = "add_cesd_minus_lonely", contrast = "2_vs_0")
  ) %>%
    mutate(cohort = cohort_name, n = nrow(df_model))
}

build_charls <- function() {
  vars <- c(
    "ID", "ragender", "r2agey", "h2hhres", "r2flonel",
    "r2cesd10",
    "raeducl", "hh2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adlab_c", "r3adlab_c", "r2iadla", "r3iadla",
    "r2wtrespl"
  )
  raw <- read_dta("data/interim/extracted/charls/H_CHARLS_D_Data.dta", col_select = all_of(vars)) %>% as_tibble()

  # CHARLS lonely item is 1..4; map to 0..3 to match CESD item scoring.
  lonely_item_score <- clean_num(raw$r2flonel) - 1

  df <- raw %>%
    transmute(
      cohort = "CHARLS",
      id = as.character(ID),
      age = clean_num(r2agey),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2wtrespl),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin_lonely_charls(r2flonel),
      cesd_total = clean_num(r2cesd10),
      cesd_minus_lonely = clean_num(r2cesd10) - lonely_item_score,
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

  df_model <- df %>%
    filter(
      baseline_intact == 1,
      !is.na(incident_decline),
      !is.na(living_alone),
      !is.na(lonely_any),
      !is.na(educ3),
      !is.na(wealth_tertile),
      !is.na(mm_count),
      !is.na(cesd_total),
      !is.na(cesd_minus_lonely)
    )

  list(df_model = df_model)
}

build_elsa <- function() {
  vars <- c(
    "idauniq", "ragender", "r2agey", "h2hhres", "r2flone",
    "r2cesd",
    "raeducl", "h2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adla", "r3adla", "r2iadla", "r3iadla",
    "r2lwtresp", "r2strat", "r2clust"
  )
  raw <- read_dta("data/interim/extracted/elsa/gh_elsa_h.dta", col_select = all_of(vars)) %>% as_tibble()

  df <- raw %>%
    transmute(
      cohort = "ELSA",
      id = as.character(idauniq),
      age = clean_num(r2agey),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2lwtresp),
      strata = clean_num(r2strat),
      clust = clean_num(r2clust),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin01(r2flone),
      cesd_total = clean_num(r2cesd),
      cesd_minus_lonely = clean_num(r2cesd) - clean_num(r2flone),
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

  df_model <- df %>%
    filter(
      baseline_intact == 1,
      !is.na(incident_decline),
      !is.na(living_alone),
      !is.na(lonely_any),
      !is.na(educ3),
      !is.na(wealth_tertile),
      !is.na(mm_count),
      !is.na(cesd_total),
      !is.na(cesd_minus_lonely)
    )

  list(df_model = df_model)
}

build_hrs <- function() {
  vars <- c(
    "hhidpn", "ragender", "r2agey_m", "h2hhres", "r2flone",
    "r2cesd",
    "raeduc", "h2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adl5a", "r3adl5a", "r2iadl5a", "r3iadl5a",
    "r2wtresp", "raestrat"
  )
  raw <- read_dta("data/interim/extracted/hrs/randhrs1992_2022v1.dta", col_select = all_of(vars)) %>% as_tibble()

  df <- raw %>%
    transmute(
      cohort = "HRS",
      id = as.character(hhidpn),
      age = clean_num(r2agey_m),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2wtresp),
      strata = clean_num(raestrat),
      living_alone = bin_living_alone(h2hhres),
      lonely_any = bin01(r2flone),
      cesd_total = clean_num(r2cesd),
      cesd_minus_lonely = clean_num(r2cesd) - clean_num(r2flone),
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

  df_model <- df %>%
    filter(
      baseline_intact == 1,
      !is.na(incident_decline),
      !is.na(living_alone),
      !is.na(lonely_any),
      !is.na(educ3),
      !is.na(wealth_tertile),
      !is.na(mm_count),
      !is.na(cesd_total),
      !is.na(cesd_minus_lonely)
    )

  list(df_model = df_model)
}

run_one <- function(bundle, cohort_name) {
  df_model <- bundle$df_model

  if (cohort_name == "ELSA") {
    des_model <- svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else if (cohort_name == "HRS") {
    des_model <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else {
    des_model <- svydesign(ids = ~1, weights = ~w, data = df_model)
  }

  fit_models(df_model, des_model, cohort_name)
}

out <- bind_rows(
  run_one(build_charls(), "CHARLS"),
  run_one(build_elsa(), "ELSA"),
  run_one(build_hrs(), "HRS")
)

write_tsv(out, "results/sensitivity/depression_overlap_sensitivity.tsv")
cat("Wrote: results/sensitivity/depression_overlap_sensitivity.tsv\n")

