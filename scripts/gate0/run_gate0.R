suppressPackageStartupMessages({
  library(dplyr)
  library(haven)
  library(survey)
})

# Gate 0: cross-cohort measurement gate (lightweight, reproducible)
# Baseline wave = 2, follow-up wave = 3 (aligned ~2-year windows across cohorts)

out_dir <- "results/harmonization"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clean_num <- function(x) {
  x <- as.numeric(x)
  x[x < 0] <- NA_real_
  x
}

bin_lonely_charls <- function(x) {
  x <- clean_num(x)
  # CHARLS CESD lonely item coded 1..4 (1=rarely ... 4=most). Define "any" lonely as >=2.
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

make_design <- function(df, weight, strata = NULL, ids = NULL) {
  if (!is.null(strata) && !is.null(ids)) {
    svydesign(ids = as.formula(paste0("~", ids)), strata = as.formula(paste0("~", strata)), weights = as.formula(paste0("~", weight)), data = df, nest = TRUE)
  } else {
    svydesign(ids = ~1, weights = as.formula(paste0("~", weight)), data = df)
  }
}

read_charls <- function(path) {
  vars <- c(
    "ID", "ragender", "r2agey", "h2hhres", "r2flonel",
    "r2adlab_c", "r3adlab_c", "r2iadla", "r3iadla",
    "r2wtrespl"
  )
  df <- read_dta(path, col_select = all_of(vars)) %>% as_tibble()

  df %>%
    transmute(
      cohort = "CHARLS",
      id = as.character(ID),
      age = clean_num(r2agey),
      female = ifelse(clean_num(ragender) == 2, 1, ifelse(clean_num(ragender) == 1, 0, NA_real_)),
      w = clean_num(r2wtrespl),
      living_alone = bin_living_alone(h2hhres),
      lonely = bin_lonely_charls(r2flonel),
      adl0 = bin_any_lim(r2adlab_c),
      adl1 = bin_any_lim(r3adlab_c),
      iadl0 = bin_any_lim(r2iadla),
      iadl1 = bin_any_lim(r3iadla)
    )
}

read_elsa <- function(path) {
  vars <- c(
    "idauniq", "ragender", "r2agey", "h2hhres", "r2flone",
    "r2adla", "r3adla", "r2iadla", "r3iadla",
    "r2lwtresp", "r2strat", "r2clust"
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
      living_alone = bin_living_alone(h2hhres),
      lonely = bin_lonely_01(r2flone),
      adl0 = bin_any_lim(r2adla),
      adl1 = bin_any_lim(r3adla),
      iadl0 = bin_any_lim(r2iadla),
      iadl1 = bin_any_lim(r3iadla)
    )
}

read_hrs <- function(path) {
  vars <- c(
    "hhidpn", "ragender", "r2agey_m", "h2hhres", "r2flone",
    "r2adl5a", "r3adl5a", "r2iadl5a", "r3iadl5a",
    "r2wtresp", "raestrat"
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
      living_alone = bin_living_alone(h2hhres),
      lonely = bin_lonely_01(r2flone),
      adl0 = bin_any_lim(r2adl5a),
      adl1 = bin_any_lim(r3adl5a),
      iadl0 = bin_any_lim(r2iadl5a),
      iadl1 = bin_any_lim(r3iadl5a)
    )
}

make_gate_df <- function(df) {
  df %>%
    mutate(
      baseline_intact = ifelse(adl0 == 0 & iadl0 == 0, 1, ifelse(is.na(adl0) | is.na(iadl0), NA_real_, 0)),
      followup_any_lim = ifelse(adl1 == 1 | iadl1 == 1, 1, ifelse(is.na(adl1) & is.na(iadl1), NA_real_, 0)),
      incident_decline = ifelse(baseline_intact == 1, followup_any_lim, NA_real_)
    )
}

charls <- make_gate_df(read_charls("data/interim/extracted/charls/H_CHARLS_D_Data.dta"))
elsa <- make_gate_df(read_elsa("data/interim/extracted/elsa/gh_elsa_h.dta"))
hrs <- make_gate_df(read_hrs("data/interim/extracted/hrs/randhrs1992_2022v1.dta"))

all_df <- bind_rows(charls, elsa, hrs) %>%
  filter(!is.na(age) & age >= 50)

# Component prevalence (overall baseline)
prev_overall <- all_df %>%
  group_by(cohort) %>%
  summarise(
    n = n(),
    living_alone_prev = mean(living_alone, na.rm = TRUE),
    lonely_prev = mean(lonely, na.rm = TRUE),
    .groups = "drop"
  )

write.table(prev_overall, file = file.path(out_dir, "gate0_component_prevalence_overall.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Component prevalence (baseline intact only)
prev_intact <- all_df %>%
  filter(baseline_intact == 1) %>%
  group_by(cohort) %>%
  summarise(
    n = n(),
    living_alone_prev = mean(living_alone, na.rm = TRUE),
    lonely_prev = mean(lonely, na.rm = TRUE),
    .groups = "drop"
  )
write.table(prev_intact, file = file.path(out_dir, "gate0_component_prevalence_baseline_intact.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Simple within-cohort component correlations (phi via Pearson on binary; unweighted, documented)
cor_tbl <- all_df %>%
  group_by(cohort) %>%
  summarise(
    n_complete = sum(complete.cases(living_alone, lonely)),
    cor_livingalone_lonely = suppressWarnings(cor(living_alone, lonely, use = "complete.obs")),
    .groups = "drop"
  )
write.table(cor_tbl, file = file.path(out_dir, "gate0_component_correlations.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

# Component screens: unadjusted and minimally adjusted (age + sex), weighted
fit_component <- function(df, component_name) {
  if (length(component_name) != 1) {
    stop("component_name must be length 1, got: ", paste(component_name, collapse = ","))
  }
  component_name <- as.character(component_name)

  extract_coef <- function(mod, term) {
    if (length(term) != 1) {
      stop("term must be length 1, got: ", paste(term, collapse = ","))
    }
    cf <- coef(mod)
    if (!term %in% names(cf)) return(NA_real_)
    unname(cf[term])
  }
  extract_se <- function(mod, term) {
    if (length(term) != 1) {
      stop("term must be length 1, got: ", paste(term, collapse = ","))
    }
    v <- vcov(mod)
    if (!term %in% rownames(v)) return(NA_real_)
    sqrt(v[term, term])
  }

  df2 <- df %>%
    filter(baseline_intact == 1) %>%
    mutate(out = incident_decline) %>%
    filter(!is.na(out), !is.na(.data[[component_name]]), !is.na(w))

  cohort_name <- unique(df2$cohort)
  if (length(cohort_name) != 1) {
    stop("Expected single cohort in fit_component, got: ", paste(cohort_name, collapse = ","))
  }
  cohort_name <- cohort_name[[1]]

  if (cohort_name == "ELSA") {
    df2 <- df2 %>% filter(!is.na(strata), !is.na(clust))
  }
  if (cohort_name == "HRS") {
    df2 <- df2 %>% filter(!is.na(strata))
  }

  # ELSA has clustering/strata; HRS has strata only; CHARLS weights only in this file.
  if (cohort_name == "ELSA") {
    des <- make_design(df2, weight = "w", strata = "strata", ids = "clust")
  } else if (cohort_name == "HRS") {
    # RAND file provides strata but no PSU in this extract; use ids=~1 with strata for now.
    des <- svydesign(ids = ~1, strata = ~strata, weights = ~w, data = df2, nest = TRUE)
  } else {
    des <- make_design(df2, weight = "w")
  }

  m0 <- svyglm(reformulate(component_name, response = "out"), design = des, family = quasibinomial())
  m1 <- svyglm(reformulate(c(component_name, "age", "female"), response = "out"), design = des, family = quasibinomial())

  out <- tibble(
    cohort = cohort_name,
    component = component_name,
    model = c("unadjusted", "age_sex"),
    log_or = c(extract_coef(m0, component_name), extract_coef(m1, component_name)),
    se = c(extract_se(m0, component_name), extract_se(m1, component_name)),
    n = nrow(df2)
  ) %>%
    mutate(or = exp(log_or), ci_low = exp(log_or - 1.96 * se), ci_high = exp(log_or + 1.96 * se))

  out
}

screen_tbl <- bind_rows(
  fit_component(charls, "living_alone"),
  fit_component(charls, "lonely"),
  fit_component(elsa, "living_alone"),
  fit_component(elsa, "lonely"),
  fit_component(hrs, "living_alone"),
  fit_component(hrs, "lonely")
)

write.table(screen_tbl, file = file.path(out_dir, "gate0_component_screens.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

cat("Gate 0 complete. Outputs written to", out_dir, "\n")
