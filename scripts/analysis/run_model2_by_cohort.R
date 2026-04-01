suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(survey)
})

# Model 2 (primary adjusted) — cohort-specific, survey-aware, wave2->wave3
# Output tables are written under `results/`.

AGE_CUTOFF <- 50
BASE_WAVE <- 2
FOLLOW_WAVE <- 3

dir.create("results/descriptives", recursive = TRUE, showWarnings = FALSE)
dir.create("results/effect_sizes", recursive = TRUE, showWarnings = FALSE)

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
  # CHARLS CESD lonely item coded 1..4. Define "any lonely" as >=2.
  ifelse(is.na(x), NA_real_, ifelse(x >= 2, 1, 0))
}

harmonize_educ3_charls <- function(raeducl) {
  x <- clean_num(raeducl)
  # 0 none; 1 less than lower secondary; 2 upper secondary/voc; 3 tertiary
  ifelse(
    is.na(x),
    NA_real_,
    dplyr::case_when(
      x %in% c(0, 1) ~ 1, # low
      x == 2 ~ 2,         # mid
      x == 3 ~ 3,         # high
      TRUE ~ NA_real_
    )
  )
}

harmonize_educ3_elsa <- function(raeducl) {
  x <- clean_num(raeducl)
  # 1 less than upper secondary; 2 upper secondary/voc; 3 tertiary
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
  # 1 lt HS; 2 GED; 3 HS grad; 4 some college; 5 college+
  ifelse(
    is.na(x),
    NA_real_,
    dplyr::case_when(
      x %in% c(1, 2) ~ 1, # low
      x %in% c(3, 4) ~ 2, # mid
      x == 5 ~ 3,         # high
      TRUE ~ NA_real_
    )
  )
}

multimorbidity_count <- function(...) {
  mats <- lapply(list(...), bin01)
  m <- do.call(cbind, mats)
  nonmiss <- rowSums(!is.na(m))
  cnt <- rowSums(m, na.rm = TRUE)
  # Require at least 5/7 conditions observed to avoid "everything NA becomes 0".
  ifelse(nonmiss >= 5, cnt, NA_real_)
}

make_outcome <- function(adl0, iadl0, adl1, iadl1) {
  baseline_intact <- ifelse(adl0 == 0 & iadl0 == 0, 1, ifelse(is.na(adl0) | is.na(iadl0), NA_real_, 0))
  followup_any_lim <- ifelse(adl1 == 1 | iadl1 == 1, 1, ifelse(is.na(adl1) & is.na(iadl1), NA_real_, 0))
  incident <- ifelse(baseline_intact == 1, followup_any_lim, NA_real_)
  list(baseline_intact = baseline_intact, incident = incident)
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

fit_cohort <- function(df, cohort_name, design) {
  # Primary adjusted model (Model 2 analogue): age + sex + education + SEP + multimorbidity
  m <- svyglm(incident_decline ~ iso_cat + age + female + educ3 + wealth_tertile + mm_count, design = design, family = quasibinomial())

  tibble(cohort = cohort_name) %>%
    bind_cols(
      bind_rows(
        extract_or(m, "iso_cat1"),
        extract_or(m, "iso_cat2")
      )
    )
}

compute_weighted_wealth_tertiles <- function(df, design) {
  # Use design-based quantiles; fallback to unweighted if quantiles fail.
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

make_flow <- function(df, cohort_name) {
  tibble(
    cohort = cohort_name,
    age_cutoff = AGE_CUTOFF,
    n_age_eligible = nrow(df),
    n_baseline_intact = sum(df$baseline_intact == 1, na.rm = TRUE),
    n_baseline_intact_nonmissing_exposure = sum(df$baseline_intact == 1 & !is.na(df$living_alone) & !is.na(df$lonely_any), na.rm = TRUE),
    n_analyzable = sum(df$baseline_intact == 1 & !is.na(df$incident_decline) & !is.na(df$living_alone) & !is.na(df$lonely_any) & !is.na(df$educ3) & !is.na(df$wealth_tertile) & !is.na(df$mm_count), na.rm = TRUE)
  )
}

run_one <- function(bundle, cohort_name) {
  df <- bundle$df
  des <- bundle$design

  flow <- make_flow(df, cohort_name)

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

  # Rebuild design on the analysis subset to ensure consistent rows.
  if (cohort_name == "ELSA") {
    des_model <- svydesign(ids = ~clust, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else if (cohort_name == "HRS") {
    des_model <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df_model, nest = TRUE)
  } else {
    des_model <- svydesign(ids = ~1, weights = ~w, data = df_model)
  }

  eff <- fit_cohort(df_model, cohort_name, des_model)

  list(flow = flow, effects = eff)
}

charls <- run_one(build_charls(), "CHARLS")
elsa <- run_one(build_elsa(), "ELSA")
hrs <- run_one(build_hrs(), "HRS")

flow_tbl <- bind_rows(charls$flow, elsa$flow, hrs$flow)
write.table(flow_tbl, file = "results/descriptives/cohort_flow_w2w3.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

effects_tbl <- bind_rows(charls$effects, elsa$effects, hrs$effects)
write.table(effects_tbl, file = "results/effect_sizes/model2_iso2c_by_cohort.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

cat("Done. Wrote:\n- results/descriptives/cohort_flow_w2w3.tsv\n- results/effect_sizes/model2_iso2c_by_cohort.tsv\n")
