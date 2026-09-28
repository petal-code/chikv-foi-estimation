library(tidyverse)
library(lubridate)
library(cmdstanr)

source("R/constants.R")
source("R/draws.R")
source("R/data_sinan.R")
source("R/data_gal.R")
source("R/data_population.R")
source("R/age_multipliers.R")

df_national <- load_df_gal()
df_severe   <- load_df_national()

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_national_age <- build_pop_national_age(pop_raw)

age_mult <- build_age_multipliers(df_national, df_severe, pop_national_age)
q_vec <- age_mult$q
h_vec <- age_mult$h
d_vec <- age_mult$d

cat("q ref:", age_labels[which.max(q_vec)], "\n")
cat("h ref:", age_labels[which.max(h_vec)], "\n")
cat("d ref:", age_labels[which.max(d_vec)], "\n\n")

load("data/cohort/Brazil_CHIKV serology survey_Nov 2023.RData")
load("data/cohort/Brazil_CHIKV serology survey_Jun 2024.RData")
load("data/cohort/Brazil_CHIKV serology survey_Jun 2025.RData")
load("data/cohort/Brazil_CHIKV serology survey_Cuiabá.RData")

parse_sero_df <- function(df, municipality, survey_year) {
  df <- df %>% rename_with(~ gsub("CHKG[-.]1_", "CHKG1_", .x))
  df %>%
    transmute(
      region      = municipality,
      survey_year = survey_year,
      age_int     = as.integer(floor(
        as.numeric(difftime(as.Date(DONATION_DATE),
                            as.Date(BIRTH_DATE),
                            units = "days")) / 365.25
      )),
      sero_pos = as.integer(CHKG1_INTERPRETATION == "Positivo")
    ) %>%
    filter(!is.na(age_int), !is.na(sero_pos), age_int >= 0)
}

parse_sero_cuiaba <- function(df, survey_year) {
  df %>%
    filter(interpretacao %in% c(0, 1)) %>%
    transmute(
      region      = "Cuiabá",
      survey_year = survey_year,
      age_int     = as.integer(idade),
      sero_pos    = as.integer(interpretacao == 1)
    ) %>%
    filter(!is.na(age_int), !is.na(sero_pos), age_int >= 0)
}

survey_years <- c(2023, 2024, 2025)
T_survey     <- length(survey_years)

sero_individual <- bind_rows(
  map_dfr(cohort_muni_info$region_label[1:7],
          ~ parse_sero_df(get(paste0("df_", .x, "_Nov23")), .x, 2023)),
  map_dfr(cohort_muni_info$region_label[1:7],
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun24")), .x, 2024)),
  map_dfr(cohort_muni_info$region_label[1:7],
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun25")), .x, 2025)),
  parse_sero_cuiaba(df_Cuiabá_2024, 2024),
  parse_sero_cuiaba(df_Cuiabá_2025, 2025)
) %>%
  left_join(cohort_muni_info %>% select(region_label, co_municipio),
            by = c("region" = "region_label"))

sero_a_binned <- sero_individual %>%
  mutate(
    age_grp = cut(age_int,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  filter(!is.na(age_grp)) %>%
  group_by(co_municipio, survey_year, age_grp) %>%
  summarise(pos = sum(sero_pos), tested = n(), .groups = "drop")

ref_serodata_raw <- read_csv("data/ref_serodata.csv",
                             locale = locale(encoding = "UTF-8")) %>%
  mutate(co_municipio = as.integer(co_municipio),
         age_lo       = as.integer(round(age_lo)),
         age_hi       = as.integer(round(age_hi)))

lit_sero <- ref_serodata_raw %>%
  mutate(co_municipio = if_else(co_municipio == 355030L &
                                  grepl("Sebasti", Municipality),
                                355250L, co_municipio)) %>%
  mutate(
    age_lo = case_when(is.na(age_lo) | (age_lo == 0L & age_hi == 0L) ~ 5L,
                       TRUE ~ age_lo),
    age_hi = case_when(is.na(age_hi) | age_hi == 0L ~ 49L,
                       TRUE ~ age_hi)
  ) %>%
  mutate(survey_yr = as.integer(round(year_model)),
         age_hi    = pmin(age_hi, 80L)) %>%
  filter(!is.na(co_municipio), !is.na(pos), !is.na(tested),
         tested > 0, pos <= tested, age_lo <= age_hi, age_lo >= 0,
         survey_yr >= year_start, survey_yr <= max(years)) %>%
  select(-any_of("Municipality")) %>%
  left_join(unified_muni_info, by = "co_municipio") %>%
  filter(!is.na(Municipality)) %>%
  group_by(co_municipio, Municipality, survey_yr) %>%
  summarise(pos = sum(pos), tested = sum(tested),
            age_lo = min(age_lo), age_hi = max(age_hi),
            .groups = "drop") %>%
  mutate(survey_yr_idx = survey_yr - year_start + 1L)

stopifnot(all(c("co_municipio", "Municipality", "survey_yr", "survey_yr_idx",
                "pos", "tested", "age_lo", "age_hi") %in% names(lit_sero)))

cat("Sero-B municipalities:", n_distinct(lit_sero$co_municipio),
    "| rows:", nrow(lit_sero), "\n\n")

pop_2015_age <- build_pop_muni_age(pop_raw)

mod <- cmdstan_model("stan/anchor.stan", force_recompile = TRUE)

parse_idx2 <- function(df) {
  idx <- str_match(df$variable, "\\[(\\d+),(\\d+)\\]")
  df %>% mutate(i1 = as.integer(idx[, 2]), i2 = as.integer(idx[, 3]))
}

build_stan_data <- function(muni_code) {
  
  cases_j <- df_national %>%
    filter(co_municipio == muni_code) %>%
    group_by(age_grp, year) %>%
    summarise(n = n(), .groups = "drop")
  
  cases_arr_j <- array(0L, dim = c(A_age, T))
  for (k in seq_len(nrow(cases_j))) {
    a <- match(as.character(cases_j$age_grp[k]), age_labels)
    t <- match(cases_j$year[k], years)
    if (!anyNA(c(a, t))) cases_arr_j[a, t] <- cases_j$n[k]
  }
  
  hosp_j <- df_severe %>%
    filter(co_municipio == muni_code, hosp) %>%
    group_by(age_grp, year) %>%
    summarise(n = n(), .groups = "drop")
  
  hosp_arr_j <- array(0L, dim = c(A_age, T))
  for (k in seq_len(nrow(hosp_j))) {
    a <- match(as.character(hosp_j$age_grp[k]), age_labels)
    t <- match(hosp_j$year[k], years)
    if (!anyNA(c(a, t))) hosp_arr_j[a, t] <- hosp_j$n[k]
  }
  
  death_j <- df_severe %>%
    filter(co_municipio == muni_code, death) %>%
    group_by(age_grp, year) %>%
    summarise(n = n(), .groups = "drop")
  
  death_arr_j <- array(0L, dim = c(A_age, T))
  for (k in seq_len(nrow(death_j))) {
    a <- match(as.character(death_j$age_grp[k]), age_labels)
    t <- match(death_j$year[k], years)
    if (!anyNA(c(a, t))) death_arr_j[a, t] <- death_j$n[k]
  }
  
  pop_j    <- pop_2015_age %>% filter(co_municipio == muni_code)
  N_init_j <- rep(0.0, A_age)
  for (k in seq_len(nrow(pop_j))) {
    a <- match(as.character(pop_j$age_grp[k]), age_labels)
    if (!is.na(a)) N_init_j[a] <- pop_j$pop[k]
  }
  N_init_j <- pmax(N_init_j, 1.0)
  
  has_sero_a        <- as.integer(muni_code %in% cohort_muni_info$co_municipio)
  pos_sero_a_arr    <- array(0L, dim = c(A_age, T_survey))
  tested_sero_a_arr <- array(0L, dim = c(A_age, T_survey))
  
  if (has_sero_a) {
    sero_j <- sero_a_binned %>% filter(co_municipio == muni_code)
    for (k in seq_len(nrow(sero_j))) {
      a <- match(as.character(sero_j$age_grp[k]), age_labels)
      s <- match(sero_j$survey_year[k], survey_years)
      if (!anyNA(c(a, s))) {
        pos_sero_a_arr[a, s]    <- sero_j$pos[k]
        tested_sero_a_arr[a, s] <- sero_j$tested[k]
      }
    }
  }
  
  sero_b_j   <- lit_sero %>% filter(co_municipio == muni_code)
  has_sero_b <- as.integer(nrow(sero_b_j) > 0)
  N_ref_b    <- nrow(sero_b_j)
  
  if (N_ref_b == 0) {
    age_lo_b_j        <- integer(0)
    age_hi_b_j        <- integer(0)
    survey_yr_b_idx_j <- integer(0)
    pos_b_j           <- integer(0)
    tested_b_j        <- integer(0)
  } else {
    age_lo_b_j        <- as.array(sero_b_j$age_lo)
    age_hi_b_j        <- as.array(sero_b_j$age_hi)
    survey_yr_b_idx_j <- as.array(sero_b_j$survey_yr_idx)
    pos_b_j           <- as.array(as.integer(sero_b_j$pos))
    tested_b_j        <- as.array(as.integer(sero_b_j$tested))
  }
  
  list(
    T          = T,
    A_age      = A_age,
    year_start = year_start,
    has_sero_a = has_sero_a,
    has_sero_b = has_sero_b,
    hosp_valid  = as.array(hosp_valid),
    death_valid = as.array(death_valid),
    cases  = cases_arr_j,
    hosp   = hosp_arr_j,
    deaths = death_arr_j,
    T_survey        = T_survey,
    survey_year_idx = as.array(match(survey_years, years)),
    pos_sero_a      = pos_sero_a_arr,
    tested_sero_a   = tested_sero_a_arr,
    N_ref_b           = N_ref_b,
    age_lo_b          = age_lo_b_j,
    age_hi_b          = age_hi_b_j,
    survey_yr_b_idx   = survey_yr_b_idx_j,
    pos_b             = pos_b_j,
    tested_b          = tested_b_j,
    q      = as.array(q_vec),
    h      = as.array(h_vec),
    d      = as.array(d_vec),
    N_init = N_init_j
  )
}

fit_single <- function(muni_code) {
  muni_name <- unified_muni_info$Municipality[
    unified_muni_info$co_municipio == muni_code]
  if (length(muni_name) == 0) muni_name <- as.character(muni_code)
  
  cat("Fitting:", muni_name, "(", muni_code, ")\n")
  
  sd_j <- tryCatch(
    build_stan_data(muni_code),
    error = function(e) { cat("  Data error:", e$message, "\n"); NULL }
  )
  if (is.null(sd_j)) return(NULL)
  
  N_total <- sum(sd_j$N_init)
  cat("  Cases:", sum(sd_j$cases),
      "| Hosp:", sum(sd_j$hosp),
      "| Death:", sum(sd_j$deaths),
      "| Sero-A:", sd_j$has_sero_a,
      "| Sero-B:", sd_j$has_sero_b, "\n")
  
  fit_j <- tryCatch(
    mod$sample(
      data            = sd_j,
      seed            = 42,
      chains          = 4,
      parallel_chains = 4,
      iter_warmup     = 500,
      iter_sampling   = 500,
      refresh         = 0,
      show_messages   = FALSE,
      init            = function() list(
        lambda    = rep(0.05, T),
        rho       = rep(0.05, T),
        rho_hosp  = 0.05,
        rho_death = 0.001,
        phi_cases = 10,
        phi_hosp  = 10
      )
    ),
    error = function(e) { cat("  Fit error:", e$message, "\n"); NULL }
  )
  if (is.null(fit_j)) return(NULL)
  
  # ── Draw-level ratios (case/hosp/death paired within the same
  #    posterior draw) ─────────────────────────────────────────────
  draws_rho_mat       <- fit_j$draws("rho", format = "matrix")
  draws_rho_avg        <- rowMeans(draws_rho_mat)
  draws_rho_hosp_vec   <- as.vector(fit_j$draws("rho_hosp",  format = "matrix"))
  draws_rho_death_vec  <- as.vector(fit_j$draws("rho_death", format = "matrix"))
  
  ratio_case_hosp_draws  <- draws_rho_avg / draws_rho_hosp_vec
  ratio_case_death_draws <- draws_rho_avg / draws_rho_death_vec
  ratio_hosp_death_draws <- draws_rho_hosp_vec / draws_rho_death_vec
  
  uf_ratio_s <- tibble(
    co_municipio          = muni_code,
    Municipality          = muni_name,
    ratio_case_hosp_mean  = mean(ratio_case_hosp_draws),
    ratio_case_hosp_q5    = quantile(ratio_case_hosp_draws, 0.05),
    ratio_case_hosp_q95   = quantile(ratio_case_hosp_draws, 0.95),
    `ratio_case_hosp_q2.5`  = quantile(ratio_case_hosp_draws, 0.025),
    `ratio_case_hosp_q97.5` = quantile(ratio_case_hosp_draws, 0.975),
    ratio_case_death_mean = mean(ratio_case_death_draws),
    ratio_case_death_q5   = quantile(ratio_case_death_draws, 0.05),
    ratio_case_death_q95  = quantile(ratio_case_death_draws, 0.95),
    `ratio_case_death_q2.5`  = quantile(ratio_case_death_draws, 0.025),
    `ratio_case_death_q97.5` = quantile(ratio_case_death_draws, 0.975),
    ratio_hosp_death_mean = mean(ratio_hosp_death_draws),
    ratio_hosp_death_q5   = quantile(ratio_hosp_death_draws, 0.05),
    ratio_hosp_death_q95  = quantile(ratio_hosp_death_draws, 0.95),
    `ratio_hosp_death_q2.5`  = quantile(ratio_hosp_death_draws, 0.025),
    `ratio_hosp_death_q97.5` = quantile(ratio_hosp_death_draws, 0.975)
  )
  
  lambda_s <- summarise_fit(fit_j, "lambda") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  rho_s <- summarise_fit(fit_j, "rho") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  rho_hosp_s <- summarise_fit(fit_j, "rho_hosp") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name)
  
  rho_death_s <- summarise_fit(fit_j, "rho_death") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name)
  
  true_inf_s <- summarise_fit(fit_j, "true_infections") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  pi_pop_s <- summarise_fit(fit_j, "pi_pop_full") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  agg_pred_draws <- function(fit, varname) {
    draws_arr <- fit$draws(varname, format = "array")
    n_draws <- dim(draws_arr)[1] * dim(draws_arr)[2]
    draws_mat <- matrix(as.numeric(draws_arr), nrow = n_draws)
    draws_3d <- array(draws_mat, dim = c(n_draws, A_age, T))
    draws_t <- apply(draws_3d, c(1, 3), sum)
    tibble(
      year        = years,
      pred_mean   = apply(draws_t, 2, mean),
      pred_median = apply(draws_t, 2, quantile, 0.5),
      pred_q5     = apply(draws_t, 2, quantile, 0.05),
      pred_q95    = apply(draws_t, 2, quantile, 0.95),
      `pred_q2.5`  = apply(draws_t, 2, quantile, 0.025),
      `pred_q97.5` = apply(draws_t, 2, quantile, 0.975)
    )
  }
  
  cases_pred_s <- agg_pred_draws(fit_j, "cases_pred") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  cases_obs_s <- apply(sd_j$cases, 2, sum) %>%
    tibble(year = years, obs_cases = .) %>%
    mutate(co_municipio = muni_code, Municipality = muni_name,
           incidence = obs_cases / N_total * 1e5)
  
  hosp_pred_s <- agg_pred_draws(fit_j, "hosp_pred") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  hosp_obs_s <- apply(sd_j$hosp, 2, sum) %>%
    tibble(year = years, obs_hosp = .) %>%
    filter(year >= 2017) %>%
    mutate(co_municipio = muni_code, Municipality = muni_name,
           hosp_inc = obs_hosp / N_total * 1e5)
  
  death_pred_s <- agg_pred_draws(fit_j, "death_pred") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  death_obs_s <- apply(sd_j$deaths, 2, sum) %>%
    tibble(year = years, obs_death = .) %>%
    mutate(co_municipio = muni_code, Municipality = muni_name,
           death_inc = obs_death / N_total * 1e5)
  
  cases_cum_age_s <- summarise_fit(fit_j, "cases_cum_age") %>%
    mutate(a = as.integer(str_extract(variable, "\\d+")),
           age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  hosp_cum_age_s <- summarise_fit(fit_j, "hosp_cum_age") %>%
    mutate(a = as.integer(str_extract(variable, "\\d+")),
           age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  death_cum_age_s <- summarise_fit(fit_j, "death_cum_age") %>%
    mutate(a = as.integer(str_extract(variable, "\\d+")),
           age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  cases_obs_age_s <- apply(sd_j$cases, 1, sum) %>%
    tibble(a = 1:A_age, obs_cases = .) %>%
    mutate(age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  valid_t_hosp <- which(hosp_valid == 1)
  hosp_obs_age_s <- apply(sd_j$hosp[, valid_t_hosp], 1, sum) %>%
    tibble(a = 1:A_age, obs_hosp = .) %>%
    mutate(age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  valid_t_death <- which(death_valid == 1)
  death_obs_age_s <- apply(sd_j$deaths[, valid_t_death], 1, sum) %>%
    tibble(a = 1:A_age, obs_death = .) %>%
    mutate(age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  sero_a_pred_s <- if (sd_j$has_sero_a == 1) {
    summarise_fit(fit_j, "pos_sero_a_pred") %>%
      parse_idx2() %>%
      mutate(a = i1, s = i2,
             age_grp     = factor(age_labels[a], levels = age_labels),
             survey_year = survey_years[s],
             co_municipio = muni_code, Municipality = muni_name) %>%
      left_join(
        as.data.frame.table(sd_j$tested_sero_a,
                            responseName = "tested") %>%
          rename(a = Var1, s = Var2) %>%
          mutate(a = as.integer(a), s = as.integer(s)),
        by = c("a", "s")
      ) %>%
      filter(tested > 0) %>%
      mutate(pred_prev_mean   = mean   / tested,
             pred_prev_median = median / tested,
             pred_prev_q5     = q5     / tested,
             pred_prev_q95    = q95    / tested,
             `pred_prev_q2.5`  = `q2.5`  / tested,
             `pred_prev_q97.5` = `q97.5` / tested)
  } else NULL
  
  list(
    lambda          = lambda_s,
    rho             = rho_s,
    rho_hosp        = rho_hosp_s,
    rho_death       = rho_death_s,
    true_inf        = true_inf_s,
    pi_pop          = pi_pop_s,
    cases_pred      = cases_pred_s,
    cases_obs       = cases_obs_s,
    hosp_pred       = hosp_pred_s,
    hosp_obs        = hosp_obs_s,
    death_pred      = death_pred_s,
    death_obs       = death_obs_s,
    cases_cum_age   = cases_cum_age_s,
    hosp_cum_age    = hosp_cum_age_s,
    death_cum_age   = death_cum_age_s,
    cases_obs_age   = cases_obs_age_s,
    hosp_obs_age    = hosp_obs_age_s,
    death_obs_age   = death_obs_age_s,
    sero_a_pred     = sero_a_pred_s,
    uf_ratio        = uf_ratio_s,
    has_sero_a      = sd_j$has_sero_a,
    has_sero_b      = sd_j$has_sero_b,
    diag            = fit_j$diagnostic_summary(),
    draws           = extract_param_draws(fit_j)
  )
}

sero_b_munis  <- lit_sero %>% pull(co_municipio) %>% unique()
sero_a_munis  <- cohort_muni_info$co_municipio

muni_case_summary <- df_national %>%
  filter(co_municipio %in% unified_muni_info$co_municipio) %>%
  group_by(co_municipio) %>%
  summarise(n_cases = n(), .groups = "drop") %>%
  left_join(
    pop_2015_age %>%
      group_by(co_municipio) %>%
      summarise(pop_total = sum(pop), .groups = "drop"),
    by = "co_municipio"
  ) %>%
  mutate(incidence_per_100k = n_cases / pop_total * 1e5)

muni_hosp_summary <- df_severe %>%
  filter(hosp, year >= 2017,
         co_municipio %in% unified_muni_info$co_municipio) %>%
  group_by(co_municipio) %>%
  summarise(n_hosp = n(), .groups = "drop")

muni_death_summary <- df_severe %>%
  filter(death,
         co_municipio %in% unified_muni_info$co_municipio) %>%
  group_by(co_municipio) %>%
  summarise(n_death = n(), .groups = "drop")

muni_filter_df <- unified_muni_info %>%
  left_join(muni_case_summary,  by = "co_municipio") %>%
  left_join(muni_hosp_summary,  by = "co_municipio") %>%
  left_join(muni_death_summary, by = "co_municipio") %>%
  mutate(
    n_cases  = replace_na(n_cases,  0),
    n_hosp   = replace_na(n_hosp,   0),
    n_death  = replace_na(n_death,  0),
    pop_total = replace_na(pop_total, 1),
    incidence_per_100k = replace_na(incidence_per_100k, 0),
    is_sero_a = co_municipio %in% sero_a_munis,
    is_sero_b = co_municipio %in% sero_b_munis
  )

munis_sero_b_ok <- df_national %>%
  filter(co_municipio %in% sero_b_munis) %>%
  group_by(co_municipio, year) %>%
  summarise(n = n(), .groups = "drop") %>%
  left_join(lit_sero %>% select(co_municipio, survey_yr),
            by = "co_municipio") %>%
  filter(year < survey_yr) %>%
  group_by(co_municipio) %>%
  summarise(n_years_before = n_distinct(year), .groups = "drop") %>%
  filter(n_years_before >= 1) %>%
  pull(co_municipio)

target_munis <- muni_filter_df %>%
  filter(
    is_sero_a |
      (is_sero_b & !is_sero_a &
         (n_hosp >= 1 & n_death >= 1) &
         co_municipio %in% munis_sero_b_ok) |
      (!is_sero_a & !is_sero_b &
         (n_hosp >= 1 & n_death >= 1))
  ) %>%
  pull(co_municipio)

cat("Target municipalities:", length(target_munis), "\n")
muni_filter_df %>%
  filter(co_municipio %in% target_munis) %>%
  mutate(
    sero_a = if_else(is_sero_a, "A", ""),
    sero_b = if_else(is_sero_b, "B", "")
  ) %>%
  arrange(Municipality) %>%
  select(co_municipio, Municipality, n_cases, incidence_per_100k,
         n_hosp, n_death, sero_a, sero_b) %>%
  print(n = Inf)

dir.create("results", showWarnings = FALSE)

results <- map(target_munis, fit_single)
names(results) <- as.character(target_munis)
results <- results[!sapply(results, is.null)]
cat("Successful fits:", length(results), "/", length(target_munis), "\n\n")

anchor_split <- split_draws(results)
results      <- anchor_split$summaries
draws_anchor <- anchor_split$draws

saveRDS(results, "results/chikv_results.rds")
cat("Anchor results saved to results/chikv_results.rds\n")

saveRDS(draws_anchor, "results/chikv_anchor_draws.rds")
cat("Parameter draws saved to results/chikv_anchor_draws.rds  (",
    length(draws_anchor), "municipalities,", draws_n(draws_anchor), "draws each,",
    round(file.size("results/chikv_anchor_draws.rds") / 1024^2), "MB )\n")
