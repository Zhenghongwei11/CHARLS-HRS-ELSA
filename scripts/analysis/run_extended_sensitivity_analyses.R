suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(readr)
  library(survey)
  library(tidyr)
})

# Extended sensitivity analyses for the cross-national nursing manuscript.
# Outputs cover outcome definition, risk scale, age band, missingness, and
# follow-up interview/death status.

AGE_CUTOFF <- 50

dir.create("results/sensitivity", recursive = TRUE, showWarnings = FALSE)
dir.create("results/missingness", recursive = TRUE, showWarnings = FALSE)
dir.create("results/absolute_risk", recursive = TRUE, showWarnings = FALSE)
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
  ifelse(is.na(x), NA_real_, case_when(
    x %in% c(0, 1) ~ 1,
    x == 2 ~ 2,
    x == 3 ~ 3,
    TRUE ~ NA_real_
  ))
}

harmonize_educ3_elsa <- function(raeducl) {
  x <- clean_num(raeducl)
  ifelse(is.na(x), NA_real_, case_when(
    x == 1 ~ 1,
    x == 2 ~ 2,
    x == 3 ~ 3,
    TRUE ~ NA_real_
  ))
}

harmonize_educ3_hrs <- function(raeduc) {
  x <- clean_num(raeduc)
  ifelse(is.na(x), NA_real_, case_when(
    x %in% c(1, 2) ~ 1,
    x %in% c(3, 4) ~ 2,
    x == 5 ~ 3,
    TRUE ~ NA_real_
  ))
}

multimorbidity_count <- function(...) {
  mats <- lapply(list(...), bin01)
  m <- do.call(cbind, mats)
  nonmiss <- rowSums(!is.na(m))
  cnt <- rowSums(m, na.rm = TRUE)
  ifelse(nonmiss >= 5, cnt, NA_real_)
}

make_combined_outcome <- function(adl0, iadl0, adl1, iadl1) {
  baseline_intact <- ifelse(adl0 == 0 & iadl0 == 0, 1, ifelse(is.na(adl0) | is.na(iadl0), NA_real_, 0))
  followup_any_lim <- ifelse(adl1 == 1 | iadl1 == 1, 1, ifelse(is.na(adl1) & is.na(iadl1), NA_real_, 0))
  incident <- ifelse(baseline_intact == 1, followup_any_lim, NA_real_)
  list(baseline_intact = baseline_intact, incident = incident)
}

make_adl_outcome <- function(adl0, adl1) {
  baseline_intact <- ifelse(adl0 == 0, 1, ifelse(is.na(adl0), NA_real_, 0))
  incident <- ifelse(baseline_intact == 1, adl1, NA_real_)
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
  cut(df$wealth, breaks = c(-Inf, q[1], q[2], Inf), labels = c(1, 2, 3), include.lowest = TRUE) %>%
    as.numeric()
}

prep_model_df <- function(df, outcome_var = "incident_decline", intact_var = "baseline_intact", age_min = NULL, age_max = NULL) {
  out <- df %>%
    filter(
      .data[[intact_var]] == 1,
      !is.na(.data[[outcome_var]]),
      !is.na(living_alone),
      !is.na(lonely_any),
      !is.na(educ3),
      !is.na(wealth_tertile),
      !is.na(mm_count)
    )
  if (!is.null(age_min)) out <- out %>% filter(age >= age_min)
  if (!is.null(age_max)) out <- out %>% filter(age <= age_max)

  out %>%
    mutate(
      outcome = .data[[outcome_var]],
      iso_score = living_alone + lonely_any,
      iso_cat = factor(iso_score, levels = c(0, 1, 2), labels = c("0", "1", "2")),
      wealth_tertile = factor(wealth_tertile, levels = c(1, 2, 3), labels = c("low", "mid", "high")),
      educ3 = factor(educ3, levels = c(1, 2, 3), labels = c("low", "mid", "high")),
      female = factor(female, levels = c(0, 1), labels = c("male", "female"))
    )
}

make_design <- function(df, cohort_name) {
  if (cohort_name == "ELSA") {
    svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df, nest = TRUE)
  } else if (cohort_name == "HRS") {
    svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df, nest = TRUE)
  } else {
    svydesign(ids = ~1, weights = ~w, data = df)
  }
}

extract_est <- function(model, term, metric_name) {
  cf <- coef(model)
  v <- vcov(model)
  if (!term %in% names(cf)) {
    return(tibble(term = term, log_est = NA_real_, se = NA_real_, estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_))
  }
  log_est <- unname(cf[term])
  se <- sqrt(v[term, term])
  tibble(
    term = term,
    log_est = log_est,
    se = se,
    estimate = exp(log_est),
    ci_low = exp(log_est - 1.96 * se),
    ci_high = exp(log_est + 1.96 * se),
    p = 2 * pnorm(abs(log_est / se), lower.tail = FALSE),
    metric = metric_name
  )
}

fit_terms <- function(df, cohort_name, model_family, metric_name) {
  if (nrow(df) < 100 || length(unique(df$iso_cat)) < 2) {
    return(tibble(cohort = cohort_name, term = c("iso_cat1", "iso_cat2"), log_est = NA_real_, se = NA_real_, estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_, metric = metric_name, n = nrow(df), events = sum(df$outcome == 1, na.rm = TRUE)))
  }
  des <- make_design(df, cohort_name)
  m <- tryCatch(
    svyglm(outcome ~ iso_cat + age + female + educ3 + wealth_tertile + mm_count, design = des, family = model_family),
    error = function(e) NULL
  )
  if (is.null(m)) {
    return(tibble(cohort = cohort_name, term = c("iso_cat1", "iso_cat2"), log_est = NA_real_, se = NA_real_, estimate = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p = NA_real_, metric = metric_name, n = nrow(df), events = sum(df$outcome == 1, na.rm = TRUE)))
  }
  bind_rows(extract_est(m, "iso_cat1", metric_name), extract_est(m, "iso_cat2", metric_name)) %>%
    mutate(cohort = cohort_name, n = nrow(df), events = sum(df$outcome == 1, na.rm = TRUE), .before = 1)
}

status_category <- function(x) {
  x <- clean_num(x)
  case_when(
    x == 1 ~ "interviewed_alive",
    x %in% c(2, 3, 5, 6) ~ "dead_by_or_before_followup",
    x == 4 ~ "nonresponse_alive",
    x == 7 ~ "dropped_from_sample",
    x == 9 ~ "unknown_alive_or_dead",
    is.na(x) | x == 0 ~ "not_applicable_or_missing",
    TRUE ~ "other"
  )
}

build_charls <- function() {
  vars <- c(
    "ID", "ragender", "r2agey", "h2hhres", "r2flonel",
    "raeducl", "hh2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adlab_c", "r3adlab_c", "r2iadla", "r3iadla",
    "r2wtrespl", "r3iwstat"
  )
  raw <- read_dta("data/interim/extracted/charls/H_CHARLS_D_Data.dta", col_select = all_of(vars)) %>% as_tibble()
  df <- raw %>%
    transmute(
      cohort = "CHARLS",
      id = as.character(ID),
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
      iadl1 = bin_any_lim(r3iadla),
      followup_status = status_category(r3iwstat)
    ) %>%
    filter(!is.na(age) & age >= AGE_CUTOFF, !is.na(w))
  comb <- make_combined_outcome(df$adl0, df$iadl0, df$adl1, df$iadl1)
  adl <- make_adl_outcome(df$adl0, df$adl1)
  df$baseline_intact <- comb$baseline_intact
  df$incident_decline <- comb$incident
  df$adl_baseline_intact <- adl$baseline_intact
  df$adl_incident_decline <- adl$incident
  df$wealth_tertile <- compute_weighted_wealth_tertiles(df, svydesign(ids = ~1, weights = ~w, data = df))
  df
}

build_elsa <- function() {
  vars <- c(
    "idauniq", "ragender", "r2agey", "h2hhres", "r2flone",
    "raeducl", "h2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adla", "r3adla", "r2iadla", "r3iadla",
    "r2lwtresp", "r2strat", "r2clust", "r3iwstat"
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
      educ3 = harmonize_educ3_elsa(raeducl),
      wealth = clean_num(h2atotb),
      mm_count = multimorbidity_count(r2hibpe, r2diabe, r2cancre, r2lunge, r2hearte, r2stroke, r2arthre),
      adl0 = bin_any_lim(r2adla),
      adl1 = bin_any_lim(r3adla),
      iadl0 = bin_any_lim(r2iadla),
      iadl1 = bin_any_lim(r3iadla),
      followup_status = status_category(r3iwstat)
    ) %>%
    filter(!is.na(age) & age >= AGE_CUTOFF, !is.na(w), !is.na(strata), !is.na(clust))
  comb <- make_combined_outcome(df$adl0, df$iadl0, df$adl1, df$iadl1)
  adl <- make_adl_outcome(df$adl0, df$adl1)
  df$baseline_intact <- comb$baseline_intact
  df$incident_decline <- comb$incident
  df$adl_baseline_intact <- adl$baseline_intact
  df$adl_incident_decline <- adl$incident
  df$wealth_tertile <- compute_weighted_wealth_tertiles(df, svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df, nest = TRUE))
  df
}

build_hrs <- function() {
  vars <- c(
    "hhidpn", "ragender", "r2agey_m", "h2hhres", "r2flone",
    "raeduc", "h2atotb",
    "r2hibpe", "r2diabe", "r2cancre", "r2lunge", "r2hearte", "r2stroke", "r2arthre",
    "r2adl5a", "r3adl5a", "r2iadl5a", "r3iadl5a",
    "r2wtresp", "raestrat", "r3iwstat"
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
      educ3 = harmonize_educ3_hrs(raeduc),
      wealth = clean_num(h2atotb),
      mm_count = multimorbidity_count(r2hibpe, r2diabe, r2cancre, r2lunge, r2hearte, r2stroke, r2arthre),
      adl0 = bin_any_lim(r2adl5a),
      adl1 = bin_any_lim(r3adl5a),
      iadl0 = bin_any_lim(r2iadl5a),
      iadl1 = bin_any_lim(r3iadl5a),
      followup_status = status_category(r3iwstat)
    ) %>%
    filter(!is.na(age) & age >= AGE_CUTOFF, !is.na(w), !is.na(strata))
  comb <- make_combined_outcome(df$adl0, df$iadl0, df$adl1, df$iadl1)
  adl <- make_adl_outcome(df$adl0, df$adl1)
  df$baseline_intact <- comb$baseline_intact
  df$incident_decline <- comb$incident
  df$adl_baseline_intact <- adl$baseline_intact
  df$adl_incident_decline <- adl$incident
  df$wealth_tertile <- compute_weighted_wealth_tertiles(df, svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df, nest = TRUE))
  df
}

fmt_ci <- function(est, lo, hi, digits = 2) {
  ifelse(is.na(est), "NA", sprintf(paste0("%.", digits, "f (%.", digits, "f-%.", digits, "f)"), est, lo, hi))
}

fmt_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

format_model_table <- function(df, estimate_label) {
  df %>%
    mutate(
      Contrast = recode(term, iso_cat1 = "Isolation score 1 vs 0", iso_cat2 = "Isolation score 2 vs 0"),
      `Estimate (95% CI)` = fmt_ci(estimate, ci_low, ci_high),
      `P value` = fmt_p(p)
    ) %>%
    select(Cohort = cohort, Contrast, !!estimate_label := `Estimate (95% CI)`, `P value`, `No. analyzed` = n, Events = events)
}

cohorts <- list(CHARLS = build_charls(), HRS = build_hrs(), ELSA = build_elsa())

adl_only <- bind_rows(lapply(names(cohorts), function(nm) {
  df <- prep_model_df(cohorts[[nm]], outcome_var = "adl_incident_decline", intact_var = "adl_baseline_intact")
  fit_terms(df, nm, quasibinomial(), "OR")
}))
write_tsv(adl_only, "results/sensitivity/adl_only_sensitivity.tsv")
write_tsv(format_model_table(adl_only, "Adjusted OR (95% CI)"), "results/submission_tables/Table_S6_adl_only_sensitivity.tsv")

common_age <- bind_rows(lapply(names(cohorts), function(nm) {
  df <- prep_model_df(cohorts[[nm]], age_min = 65, age_max = 74)
  fit_terms(df, nm, quasibinomial(), "OR")
}))
write_tsv(common_age, "results/sensitivity/common_age_65_74_sensitivity.tsv")
write_tsv(format_model_table(common_age, "Adjusted OR (95% CI)"), "results/submission_tables/Table_S7_common_age_65_74_sensitivity.tsv")

rr <- bind_rows(lapply(names(cohorts), function(nm) {
  df <- prep_model_df(cohorts[[nm]])
  fit_terms(df, nm, quasipoisson(link = "log"), "RR")
}))
write_tsv(rr, "results/sensitivity/relative_risk_sensitivity.tsv")

pred <- read_tsv("results/absolute_risk/predicted_probabilities_iso_score.tsv", show_col_types = FALSE)
risk_diff <- pred %>%
  select(cohort, iso_score, pred, se) %>%
  pivot_wider(names_from = iso_score, values_from = c(pred, se), names_sep = "_") %>%
  transmute(
    cohort,
    contrast = c("score 1 vs 0"),
    risk_difference = pred_1 - pred_0,
    se = sqrt(se_1^2 + se_0^2),
    ci_low = risk_difference - 1.96 * se,
    ci_high = risk_difference + 1.96 * se
  ) %>%
  bind_rows(
    pred %>%
      select(cohort, iso_score, pred, se) %>%
      pivot_wider(names_from = iso_score, values_from = c(pred, se), names_sep = "_") %>%
      transmute(
        cohort,
        contrast = "score 2 vs 0",
        risk_difference = pred_2 - pred_0,
        se = sqrt(se_2^2 + se_0^2),
        ci_low = risk_difference - 1.96 * se,
        ci_high = risk_difference + 1.96 * se
      )
  ) %>%
  mutate(risk_difference_pctpt = 100 * risk_difference, ci_low_pctpt = 100 * ci_low, ci_high_pctpt = 100 * ci_high)
write_tsv(risk_diff, "results/absolute_risk/risk_differences_iso_score.tsv")

rr_fmt <- rr %>%
  mutate(Contrast = recode(term, iso_cat1 = "Isolation score 1 vs 0", iso_cat2 = "Isolation score 2 vs 0")) %>%
  select(Cohort = cohort, Contrast, `Adjusted RR (95% CI)` = estimate, rr_low = ci_low, rr_high = ci_high, rr_p = p, `No. analyzed` = n, Events = events) %>%
  mutate(`Adjusted RR (95% CI)` = fmt_ci(`Adjusted RR (95% CI)`, rr_low, rr_high), `RR P value` = fmt_p(rr_p)) %>%
  select(-rr_low, -rr_high, -rr_p)

rd_fmt <- risk_diff %>%
  mutate(
    Contrast = recode(contrast, `score 1 vs 0` = "Isolation score 1 vs 0", `score 2 vs 0` = "Isolation score 2 vs 0"),
    `Risk difference, percentage points (95% CI)` = ifelse(
      is.na(risk_difference_pctpt),
      "NA",
      sprintf("%.1f (%.1f to %.1f)", risk_difference_pctpt, ci_low_pctpt, ci_high_pctpt)
    )
  ) %>%
  select(Cohort = cohort, Contrast, `Risk difference, percentage points (95% CI)`)

write_tsv(left_join(rr_fmt, rd_fmt, by = c("Cohort", "Contrast")), "results/submission_tables/Table_S8_relative_and_absolute_risk.tsv")

missingness <- bind_rows(lapply(names(cohorts), function(nm) {
  df <- cohorts[[nm]] %>%
    filter(baseline_intact == 1, !is.na(living_alone), !is.na(lonely_any)) %>%
    mutate(
      iso_score = living_alone + lonely_any,
      missing_followup_outcome = ifelse(is.na(incident_decline), 1, 0),
      missing_covariates = ifelse(is.na(educ3) | is.na(wealth_tertile) | is.na(mm_count), 1, 0),
      analyzable = ifelse(missing_followup_outcome == 0 & missing_covariates == 0, 1, 0)
    )
  des <- make_design(df, nm)
  bind_rows(lapply(sort(unique(df$iso_score)), function(s) {
    sub <- subset(des, iso_score == s)
    vals <- svymean(~missing_followup_outcome + missing_covariates + analyzable, sub, na.rm = TRUE)
    tibble(
      cohort = nm,
      iso_score = s,
      n = sum(df$iso_score == s, na.rm = TRUE),
      missing_followup_outcome_pct = 100 * coef(vals)[["missing_followup_outcome"]],
      missing_covariates_pct = 100 * coef(vals)[["missing_covariates"]],
      analyzable_pct = 100 * coef(vals)[["analyzable"]]
    )
  }))
}))
write_tsv(missingness, "results/missingness/missingness_by_isolation.tsv")
write_tsv(
  missingness %>%
    mutate(
      `Missing follow-up outcome, %` = sprintf("%.1f", missing_followup_outcome_pct),
      `Missing covariates, %` = sprintf("%.1f", missing_covariates_pct),
      `Analyzable, %` = sprintf("%.1f", analyzable_pct)
    ) %>%
    select(Cohort = cohort, `Isolation score` = iso_score, `No. baseline-intact with exposure` = n, `Missing follow-up outcome, %`, `Missing covariates, %`, `Analyzable, %`),
  "results/submission_tables/Table_S9_missingness_by_isolation.tsv"
)

status_diag <- bind_rows(lapply(names(cohorts), function(nm) {
  df <- cohorts[[nm]] %>%
    filter(baseline_intact == 1, !is.na(living_alone), !is.na(lonely_any)) %>%
    mutate(iso_score = living_alone + lonely_any)
  bind_rows(lapply(sort(unique(df$iso_score)), function(s) {
    cats <- c("interviewed_alive", "dead_by_or_before_followup", "nonresponse_alive", "unknown_alive_or_dead", "dropped_from_sample", "not_applicable_or_missing")
    bind_rows(lapply(cats, function(cat) {
      tmp <- df %>% mutate(status_indicator = ifelse(followup_status == cat, 1, 0))
      sub <- subset(make_design(tmp, nm), iso_score == s)
      pct <- tryCatch(100 * coef(svymean(~status_indicator, sub, na.rm = TRUE))[["status_indicator"]], error = function(e) NA_real_)
      tibble(
        cohort = nm,
        iso_score = s,
        followup_status = cat,
        weighted_pct = pct,
        n = sum(df$iso_score == s & df$followup_status == cat, na.rm = TRUE)
      )
    }))
  }))
}))
write_tsv(status_diag, "results/missingness/followup_status_by_isolation.tsv")
write_tsv(
  status_diag %>%
    mutate(
      `Follow-up interview/death status` = recode(
        followup_status,
        interviewed_alive = "Interviewed and alive",
        dead_by_or_before_followup = "Died by/before follow-up wave",
        nonresponse_alive = "Non-response, known alive",
        unknown_alive_or_dead = "Alive/dead status unknown",
        dropped_from_sample = "Dropped from sample",
        not_applicable_or_missing = "Not applicable/missing"
      ),
      `Weighted %` = sprintf("%.1f", weighted_pct)
    ) %>%
    select(Cohort = cohort, `Isolation score` = iso_score, `Follow-up interview/death status`, `Weighted %`, `Unweighted no.` = n),
  "results/submission_tables/Table_S10_followup_status_by_isolation.tsv"
)

attenuation <- read_tsv("results/sensitivity/depression_overlap_sensitivity.tsv", show_col_types = FALSE) %>%
  filter(model == "add_cesd_minus_lonely", term %in% c("iso_cat1", "iso_cat2")) %>%
  select(cohort, term, depression_adjusted_or = or, depression_low = ci_low, depression_high = ci_high)

primary <- read_tsv("results/effect_sizes/model2_iso2c_by_cohort.tsv", show_col_types = FALSE) %>%
  filter(term %in% c("iso_cat1", "iso_cat2")) %>%
  select(cohort, term, primary_or = or, primary_low = ci_low, primary_high = ci_high)

dep_tbl <- primary %>%
  left_join(attenuation, by = c("cohort", "term")) %>%
  mutate(
    cohort = factor(cohort, levels = c("CHARLS", "HRS", "ELSA")),
    Contrast = recode(term, iso_cat1 = "Isolation score 1 vs 0", iso_cat2 = "Isolation score 2 vs 0"),
    `Primary adjusted OR (95% CI)` = fmt_ci(primary_or, primary_low, primary_high),
    `After CES-D excluding loneliness item OR (95% CI)` = fmt_ci(depression_adjusted_or, depression_low, depression_high)
  ) %>%
  arrange(cohort, Contrast) %>%
  select(Cohort = cohort, Contrast, `Primary adjusted OR (95% CI)`, `After CES-D excluding loneliness item OR (95% CI)`)

write_tsv(dep_tbl, "results/submission_tables/Table_S11_depression_attenuation.tsv")

cat("Wrote extended sensitivity outputs under results/sensitivity, results/missingness, results/absolute_risk, and results/submission_tables.\n")
