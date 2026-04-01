suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(survey)
  library(readr)
})

# Absolute-risk translation: marginal predicted probability of incident functional decline by iso score (0/1/2),
# computed via model-based standardization within each cohort using the fitted survey-weighted model.

AGE_CUTOFF <- 50

dir.create("results/absolute_risk", recursive = TRUE, showWarnings = FALSE)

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

prep_charls <- function() {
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

prep_elsa <- function() {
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

prep_hrs <- function() {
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

fit_and_standardize <- function(bundle, cohort_name) {
  df <- bundle$df

  df_model <- df %>%
    filter(
      baseline_intact == 1,
      !is.na(incident_decline),
      !is.na(living_alone),
      !is.na(lonely_any),
      !is.na(educ3),
      !is.na(wealth_tertile),
      !is.na(mm_count)
    ) %>%
    mutate(
      iso_score = living_alone + lonely_any,
      iso_cat = factor(iso_score, levels = c(0, 1, 2), labels = c("0", "1", "2")),
      wealth_tertile = factor(wealth_tertile, levels = c(1, 2, 3), labels = c("low", "mid", "high")),
      educ3 = factor(educ3, levels = c(1, 2, 3), labels = c("low", "mid", "high")),
      female = factor(female, levels = c(0, 1), labels = c("male", "female"))
    )

  if (cohort_name == "ELSA") {
    des_model <- svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else if (cohort_name == "HRS") {
    des_model <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else {
    des_model <- svydesign(ids = ~1, weights = ~w, data = df_model)
  }

  m <- svyglm(incident_decline ~ iso_cat + age + female + educ3 + wealth_tertile + mm_count, design = des_model, family = quasibinomial())

  out_rows <- list()
  for (lvl in c("0", "1", "2")) {
    df_new <- df_model
    df_new$iso_cat <- factor(lvl, levels = c("0", "1", "2"))
    p_hat <- as.numeric(predict(m, newdata = df_new, type = "response"))
    des_p <- update(des_model, p_hat = p_hat)
    est <- as.numeric(coef(svymean(~p_hat, des_p, na.rm = TRUE))[1])
    se <- as.numeric(SE(svymean(~p_hat, des_p, na.rm = TRUE))[1])
    out_rows[[lvl]] <- tibble(
      cohort = cohort_name,
      iso_score = as.integer(lvl),
      pred = est,
      se = se,
      ci_low = est - 1.96 * se,
      ci_high = est + 1.96 * se,
      n = nrow(df_model)
    )
  }

  bind_rows(out_rows)
}

charls <- fit_and_standardize(prep_charls(), "CHARLS")
hrs <- fit_and_standardize(prep_hrs(), "HRS")
elsa <- fit_and_standardize(prep_elsa(), "ELSA")

out <- bind_rows(charls, hrs, elsa) %>%
  mutate(
    ci_low = pmax(0, ci_low),
    ci_high = pmin(1, ci_high)
  )

write_tsv(out, "results/absolute_risk/predicted_probabilities_iso_score.tsv")
cat("Wrote: results/absolute_risk/predicted_probabilities_iso_score.tsv\n")

