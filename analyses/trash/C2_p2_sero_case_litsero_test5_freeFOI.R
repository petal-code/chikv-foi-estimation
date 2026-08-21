# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV Catalytic Model — Unified (Model A + Model B)
#
# Municipalities : 24 total (union of blood donor + literature)
# FOI            : municipality x year  (R = 24, T = 12)
# Underreporting : municipality x year  (time-varying rho)
# Sero A         : blood donor individual data, 7 municipalities
#                  (1-yr age bins, 3 survey time points)
# Sero B         : literature age-band data
#                  (aggregated pos/tested per age band)
# Cases          : SINAN notified cases, Poisson likelihood
#
# lambda: independent [0,1] parameter per municipality x year
# rho:    normal random walk on [0,1]
#   rho[r,t] ~ Normal(rho[r,t-1], sigma_rho[r])
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(lubridate)
library(cmdstanr)
library(brpop)

# ══════════════════════════════════════════════════════════════════
# 1. Stan Model
# ══════════════════════════════════════════════════════════════════

stan_code <- "
data {
  int<lower=1> R;
  int<lower=1> T;
  int          year_start;

  int<lower=1> R_A;
  int<lower=1> A_sero;
  int<lower=1> T_survey;

  array[R_A]                   int<lower=1, upper=R> sero_A_r_idx;
  array[T_survey]              int<lower=1, upper=T> survey_year_idx;
  array[A_sero]                int<lower=0>          ages_sero;
  array[R_A, A_sero, T_survey] int<lower=0>          pos_A;
  array[R_A, A_sero, T_survey] int<lower=0>          tested_A;

  int<lower=0> N_ref;
  array[N_ref] int<lower=1, upper=R> r_ref;
  array[N_ref] int<lower=0>          age_lo_ref;
  array[N_ref] int<lower=0>          age_hi_ref;
  array[N_ref] int<lower=1, upper=T> survey_yr_ref_idx;
  array[N_ref] int<lower=0>          pos_ref;
  array[N_ref] int<lower=0>          tested_ref;

  array[R, T] int<lower=0> cases;
  vector<lower=0>[R]       N_init;
}

parameters {
  // -- FOI: independent [0,1] per municipality x year ------------
  array[R, T] real<lower=0, upper=1> lambda;

  // -- Reporting rate: normal random walk on [0,1] ---------------
  array[R, T] real<lower=0, upper=1> rho;
  vector<lower=0>[R] sigma_rho;
}

transformed parameters {
  // -- Susceptible population dynamics ---------------------------
  array[R, T] real<lower=0> S;
  for (r in 1:R) {
    S[r, 1] = N_init[r];
    for (t in 2:T)
      S[r, t] = fmax(S[r, t-1] * exp(-lambda[r, t-1]), 1.0);
  }

  // -- Expected case counts --------------------------------------
  array[R, T] real<lower=0> mu_cases;
  for (r in 1:R)
    for (t in 1:T)
      mu_cases[r, t] = fmax(rho[r, t] * S[r, t] * lambda[r, t], 1e-10);

  // -- Sero A: age-specific seroprevalence -----------------------
  array[R_A, A_sero, T_survey] real<lower=0, upper=1> pi_sero_A;
  for (i in 1:R_A) {
    int r = sero_A_r_idx[i];
    for (s in 1:T_survey) {
      int ts        = survey_year_idx[s];
      int survey_yr = year_start + ts - 1;
      for (a in 1:A_sero) {
        int birth_yr = survey_yr - ages_sero[a];
        int t_birth  = birth_yr - year_start + 1;
        int t_start  = max(1, t_birth);
        real cum_foi = 0.0;
        for (t in t_start:ts)
          cum_foi += lambda[r, t];
        pi_sero_A[i, a, s] = 1.0 - exp(-cum_foi);
      }
    }
  }

  // -- Sero B: age-band averaged seroprevalence ------------------
  array[N_ref] real<lower=0, upper=1> pi_ref;
  for (i in 1:N_ref) {
    int ts        = survey_yr_ref_idx[i];
    int survey_yr = year_start + ts - 1;
    int n_ages    = age_hi_ref[i] - age_lo_ref[i] + 1;
    real cum_pi   = 0.0;
    for (a in age_lo_ref[i]:age_hi_ref[i]) {
      int birth_yr = survey_yr - a;
      int t_birth  = birth_yr - year_start + 1;
      int t_start  = max(1, t_birth);
      real cum_foi = 0.0;
      for (t in t_start:ts)
        cum_foi += lambda[r_ref[i], t];
      cum_pi += 1.0 - exp(-cum_foi);
    }
    pi_ref[i] = cum_pi / n_ages;
  }
}

model {
  // -- Rho random walk SD ----------------------------------------
  sigma_rho ~ normal(0, 1);

  // -- Rho random walk (no first-year prior) ---------------------
  for (r in 1:R)
    for (t in 2:T)
      rho[r, t] ~ normal(rho[r, t-1], sigma_rho[r]);

  // -- Sero A likelihood -----------------------------------------
  for (i in 1:R_A)
    for (s in 1:T_survey)
      for (a in 1:A_sero)
        if (tested_A[i, a, s] > 0)
          pos_A[i, a, s] ~ binomial(tested_A[i, a, s], pi_sero_A[i, a, s]);

  // -- Sero B likelihood -----------------------------------------
  for (i in 1:N_ref)
    if (tested_ref[i] > 0)
      pos_ref[i] ~ binomial(tested_ref[i], pi_ref[i]);

  // -- Case likelihood -------------------------------------------
  for (r in 1:R)
    for (t in 1:T)
      cases[r, t] ~ poisson(mu_cases[r, t]);
}

generated quantities {
  // -- Sero A posterior predictive -------------------------------
  array[R_A, A_sero, T_survey] int pos_pred_A;
  for (i in 1:R_A)
    for (s in 1:T_survey)
      for (a in 1:A_sero)
        pos_pred_A[i, a, s] = binomial_rng(tested_A[i, a, s], pi_sero_A[i, a, s]);

  // -- Sero B posterior predictive -------------------------------
  array[N_ref] int pos_pred_ref;
  for (i in 1:N_ref)
    pos_pred_ref[i] = binomial_rng(tested_ref[i], pi_ref[i]);

  // -- Case posterior predictive ---------------------------------
  array[R, T] int cases_pred;
  for (r in 1:R)
    for (t in 1:T)
      cases_pred[r, t] = poisson_rng(mu_cases[r, t]);

  // -- Sero A: full age range 0-80 (7 municipalities) ------------
  array[R_A, 81, T_survey] real<lower=0, upper=1> pi_sero_A_full;
  for (i in 1:R_A) {
    int r = sero_A_r_idx[i];
    for (s in 1:T_survey) {
      int ts        = survey_year_idx[s];
      int survey_yr = year_start + ts - 1;
      for (age in 0:80) {
        int birth_yr = survey_yr - age;
        int t_birth  = birth_yr - year_start + 1;
        int t_start  = max(1, t_birth);
        real cum_foi = 0.0;
        for (t in t_start:ts)
          cum_foi += lambda[r, t];
        pi_sero_A_full[i, age + 1, s] = 1.0 - exp(-cum_foi);
      }
    }
  }

  // -- Population-level seroprevalence: all municipalities x all years
  // Age-averaged (5-80) seroprevalence for all R municipalities
  array[R, T] real<lower=0, upper=1> pi_pop_full;
  for (r in 1:R) {
    for (t in 1:T) {
      int survey_yr = year_start + t - 1;
      real cum_pi   = 0.0;
      for (age in 5:80) {
        int birth_yr = survey_yr - age;
        int t_birth  = birth_yr - year_start + 1;
        int t_start  = max(1, t_birth);
        real cum_foi = 0.0;
        for (tt in t_start:t)
          cum_foi += lambda[r, tt];
        cum_pi += 1.0 - exp(-cum_foi);
      }
      pi_pop_full[r, t] = cum_pi / 76.0;  // 5-80: 76 age groups
    }
  }
}
"

dir.create("models", showWarnings = FALSE)
writeLines(stan_code, "models/chikv_catalytic_unified.stan")
mod <- cmdstan_model("models/chikv_catalytic_unified.stan", force_recompile = TRUE)

# ══════════════════════════════════════════════════════════════════
# 2. Unified Municipality Index
# ══════════════════════════════════════════════════════════════════

unified_muni_info <- tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 355250, 410690, 530010
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus",                "Macapá",
    "Fortaleza",       "Juazeiro do Norte",     "Quixadá",
    "Águas Belas",     "Cabrobo",               "Paulista",
    "Recife",          "Feira de Santana",      "Juazeiro",
    "Riacháo do Jacuípe", "Salvador",           "Belo Horizonte",
    "Diamantina",      "Rio de Janeiro",        "Ribeirão Preto",
    "São Carlos",      "São José do Rio Preto", "São Paulo",
    "São Sebastião",   "Curitiba",              "Brasília"
  ),
  co_estado = c(
    "AC", "AM", "AP", "CE", "CE", "CE",
    "PE", "PE", "PE", "PE", "BA", "BA",
    "BA", "BA", "MG", "MG", "RJ", "SP",
    "SP", "SP", "SP", "SP", "PR", "DF"
  )
) %>%
  mutate(r = row_number())

R_total <- nrow(unified_muni_info)

sero_A_munis <- tibble(
  co_municipio = c(310620, 410690, 230440, 130260, 261160, 330455, 355030),
  region       = c("BeloHorizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "RiodeJaneiro", "SãoPaulo")
) %>%
  left_join(unified_muni_info %>% select(co_municipio, r), by = "co_municipio") %>%
  arrange(r)

# ══════════════════════════════════════════════════════════════════
# 3. Helper Functions
# ══════════════════════════════════════════════════════════════════

parse_age_years <- function(x) {
  unit  <- as.integer(substr(as.character(x), 1, 1))
  value <- as.integer(substr(as.character(x), 2, 4))
  case_when(
    unit == 4 ~ as.numeric(value),
    unit == 3 ~ as.numeric(value) / 12,
    unit == 2 ~ as.numeric(value) / 365,
    TRUE      ~ NA_real_
  )
}

# ══════════════════════════════════════════════════════════════════
# 4. Case Data (SINAN)
# ══════════════════════════════════════════════════════════════════

df_raw_slim <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025_slim.rds")

cases_agg <- df_raw_slim %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2")) %>%
  mutate(
    co_municipio = as.integer(ID_MUNICIP),
    year         = year(DT_NOTIFIC)
  ) %>%
  filter(
    co_municipio %in% unified_muni_info$co_municipio,
    !is.na(year),
    year >= 2014,
    year <= 2025
  ) %>%
  group_by(co_municipio, year) %>%
  summarise(cases = n(), .groups = "drop")

cat("Total notified cases:", sum(cases_agg$cases), "\n")

# ══════════════════════════════════════════════════════════════════
# 5. Sero-A Data (blood donor, 2023/2024/2025)
# ══════════════════════════════════════════════════════════════════

load("data/cohort/Brazil_CHIKV serology survey_Nov 2023.RData")
load("data/cohort/Brazil_CHIKV serology survey_Jun 2024.RData")
load("data/cohort/Brazil_CHIKV serology survey_Jun 2025.RData")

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

sero_A_individual <- bind_rows(
  map_dfr(sero_A_munis$region,
          ~ parse_sero_df(get(paste0("df_", .x, "_Nov23")), .x, 2023)),
  map_dfr(sero_A_munis$region,
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun24")), .x, 2024)),
  map_dfr(sero_A_munis$region,
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun25")), .x, 2025))
)

sero_A_agg <- sero_A_individual %>%
  group_by(region, survey_year, age_int) %>%
  summarise(pos = sum(sero_pos), tested = n(), .groups = "drop")

years        <- 2014:2025
survey_years <- c(2023, 2024, 2025)
year_start   <- min(years)
T            <- length(years)
T_survey     <- length(survey_years)
ages_sero    <- sort(unique(sero_A_agg$age_int))
A_sero       <- length(ages_sero)
R_A          <- nrow(sero_A_munis)

pos_A_arr    <- array(0L, dim = c(R_A, A_sero, T_survey))
tested_A_arr <- array(0L, dim = c(R_A, A_sero, T_survey))

for (k in seq_len(nrow(sero_A_agg))) {
  i <- match(sero_A_agg$region[k],      sero_A_munis$region)
  a <- match(sero_A_agg$age_int[k],     ages_sero)
  s <- match(sero_A_agg$survey_year[k], survey_years)
  if (!anyNA(c(i, a, s))) {
    pos_A_arr[i, a, s]    <- sero_A_agg$pos[k]
    tested_A_arr[i, a, s] <- sero_A_agg$tested[k]
  }
}

cat("Sero-A total tested:", sum(tested_A_arr),
    "| positive:", sum(pos_A_arr), "\n")

# ══════════════════════════════════════════════════════════════════
# 6. Sero-B Data (literature age-band)
# ══════════════════════════════════════════════════════════════════

# ── 6a. Load raw data ─────────────────────────────────────────────
ref_serodata_raw <- read_csv("data/ref_serodata.csv",
                             locale = locale(encoding = "UTF-8")) %>%
  mutate(
    co_municipio = as.integer(co_municipio),
    age_lo       = as.integer(round(age_lo)),
    age_hi       = as.integer(round(age_hi))
  )

# ── 6b. Data cleaning ─────────────────────────────────────────────
# [Fix 1] Correct municipality code entry error
#   - São Sebastião was entered with São Paulo code (355030)
#     → corrected to 355250
# [Fix 2] Missing age information (age_lo=0 & age_hi=0, or NA)
#     → treated as 5-49 years
# [Fix 3] Fractional year_model → round() (x.5 rounds up to next year)
# [Fix 4] age_hi > 80 → clamped to 80
# [Fix 5] Multiple rows per municipality x year → sum pos/tested

ref_serodata_clean <- ref_serodata_raw %>%
  # [Fix 1] Correct municipality code
  mutate(co_municipio = if_else(co_municipio == 355030L &
                                  grepl("Sebasti", Municipality),
                                355250L, co_municipio)) %>%
  # [Fix 2] Replace missing age with 5-49
  mutate(
    age_lo = case_when(
      is.na(age_lo) | (age_lo == 0L & age_hi == 0L) ~ 5L,
      TRUE ~ age_lo
    ),
    age_hi = case_when(
      is.na(age_hi) | age_hi == 0L ~ 49L,
      TRUE ~ age_hi
    )
  ) %>%
  # [Fix 3] Determine survey year
  mutate(survey_yr = as.integer(round(year_model))) %>%
  # [Fix 4] Clamp age_hi to 80
  mutate(age_hi = pmin(age_hi, 80L)) %>%
  # Basic validity filter
  filter(
    !is.na(co_municipio),
    !is.na(pos),
    !is.na(tested),
    tested > 0,
    pos <= tested,
    age_lo <= age_hi,
    age_lo >= 0,
    survey_yr >= year_start,
    survey_yr <= max(years)
  )

cat("Sero-B rows after cleaning:", nrow(ref_serodata_clean), "\n")

# ── 6c. Municipality matching ─────────────────────────────────────
sero_b_clean <- ref_serodata_clean %>%
  select(-any_of("Municipality")) %>%
  left_join(unified_muni_info %>% select(co_municipio, Municipality, r),
            by = "co_municipio")

unmatched <- sero_b_clean %>% filter(is.na(r))
if (nrow(unmatched) > 0) {
  cat("WARNING: unmatched municipalities:\n")
  print(unmatched %>% select(co_municipio, survey_yr, age_lo, age_hi))
}

# ── 6d. Remove municipalities with no case data ───────────────────
cases_by_muni <- cases_agg %>%
  group_by(co_municipio) %>%
  summarise(total_cases = sum(cases), .groups = "drop")

munis_with_cases <- cases_by_muni %>%
  filter(total_cases > 0) %>%
  pull(co_municipio)

sero_b_clean <- sero_b_clean %>%
  filter(co_municipio %in% munis_with_cases)

cat("Sero-B rows after removing zero-case municipalities:",
    nrow(sero_b_clean), "\n")

# ── 6e. Aggregate rows by municipality x year ─────────────────────
lit_sero <- sero_b_clean %>%
  group_by(co_municipio, Municipality, r, survey_yr) %>%
  summarise(
    pos    = sum(pos),
    tested = sum(tested),
    age_lo = min(age_lo),
    age_hi = max(age_hi),
    .groups = "drop"
  ) %>%
  mutate(survey_yr_idx = survey_yr - year_start + 1L)

cat("Sero-B final rows:", nrow(lit_sero), "\n")

# ── 6f. Visualization check after cleaning ────────────────────────
lit_sero %>%
  mutate(
    prev      = pos / tested,
    age_label = paste0(age_lo, "–", age_hi)
  ) %>%
  ggplot(aes(x = survey_yr, y = prev, label = age_label)) +
  geom_point(size = 2) +
  geom_text(size = 2.3, vjust = -0.7) +
  facet_wrap(~ Municipality, ncol = 5) +
  scale_x_continuous(limits = c(2014, 2025), breaks = seq(2014, 2025, 3)) +
  scale_y_continuous(limits = c(0, 1),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(title = "Sero-B cleaned — seroprevalence by municipality and year",
       x = "Survey year", y = "Seroprevalence") +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

# ══════════════════════════════════════════════════════════════════
# 7. Population Data
# ══════════════════════════════════════════════════════════════════

N_init_df <- readRDS("data/pop/pop_all_raw_datasus.rds") %>%
  mutate(code_muni = as.integer(code_muni)) %>%
  filter(
    code_muni %in% unified_muni_info$co_municipio,
    age_group != "Total",
    year == 2014
  ) %>%
  group_by(co_municipio = code_muni) %>%
  summarise(N_init = sum(pop), .groups = "drop")

missing_pop <- setdiff(unified_muni_info$co_municipio, N_init_df$co_municipio)
if (length(missing_pop) > 0)
  warning("Missing 2014 population for: ",
          paste(missing_pop, collapse = ", "))

N_init_vec <- unified_muni_info %>%
  left_join(N_init_df, by = "co_municipio") %>%
  arrange(r) %>%
  pull(N_init) %>%
  as.numeric()

cat("N_init range:", range(round(N_init_vec), na.rm = TRUE), "\n")

# ══════════════════════════════════════════════════════════════════
# 8. Build Stan Data Arrays
# ══════════════════════════════════════════════════════════════════

cases_arr <- array(0L, dim = c(R_total, T))

for (k in seq_len(nrow(cases_agg))) {
  r <- match(cases_agg$co_municipio[k], unified_muni_info$co_municipio)
  t <- match(cases_agg$year[k],         years)
  if (!anyNA(c(r, t)))
    cases_arr[r, t] <- cases_agg$cases[k]
}

N_ref <- nrow(lit_sero)

stan_data <- list(
  R          = R_total,
  T          = T,
  year_start = year_start,
  
  R_A             = R_A,
  A_sero          = A_sero,
  T_survey        = T_survey,
  sero_A_r_idx    = as.array(sero_A_munis$r),
  survey_year_idx = as.array(match(survey_years, years)),
  ages_sero       = as.array(ages_sero),
  pos_A           = pos_A_arr,
  tested_A        = tested_A_arr,
  
  N_ref             = N_ref,
  r_ref             = as.array(lit_sero$r),
  age_lo_ref        = as.array(lit_sero$age_lo),
  age_hi_ref        = as.array(lit_sero$age_hi),
  survey_yr_ref_idx = as.array(lit_sero$survey_yr_idx),
  pos_ref           = as.array(as.integer(lit_sero$pos)),
  tested_ref        = as.array(as.integer(lit_sero$tested)),
  
  cases  = cases_arr,
  N_init = N_init_vec
)

cat("\nStan data summary:\n")
cat("  R:", R_total, "| T:", T, "| R_A:", R_A,
    "| A_sero:", A_sero, "| T_survey:", T_survey, "\n")
cat("  N_ref:", N_ref, "\n")
cat("  Total sero-A tested:", sum(tested_A_arr),
    "| positive:", sum(pos_A_arr), "\n")
cat("  Total sero-B tested:", sum(lit_sero$tested),
    "| positive:", sum(lit_sero$pos), "\n")
cat("  Total cases:", sum(cases_arr), "\n")

# ══════════════════════════════════════════════════════════════════
# 9. MCMC Sampling
# ══════════════════════════════════════════════════════════════════

# Initial values: lambda = 0.05, rho = 0.05
init_fn <- function() {
  list(
    lambda    = matrix(0.05, nrow = R_total, ncol = T),
    rho       = matrix(0.05, nrow = R_total, ncol = T),
    sigma_rho = rep(0.1, R_total)
  )
}

fit <- mod$sample(
  data            = stan_data,
  seed            = 42,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 1000,
  iter_sampling   = 1000,
  refresh         = 100,
  init            = init_fn
)

fit$diagnostic_summary()

# ══════════════════════════════════════════════════════════════════
# 10. Parameter Summaries
# ══════════════════════════════════════════════════════════════════

n_init_tbl <- tibble(r = 1:R_total, N_init = N_init_vec)

parse_idx2 <- function(df) {
  idx <- str_match(df$variable, "\\[(\\d+),(\\d+)\\]")
  df %>% mutate(i1 = as.integer(idx[, 2]), i2 = as.integer(idx[, 3]))
}

parse_idx3 <- function(df) {
  idx <- str_match(df$variable, "\\[(\\d+),(\\d+),(\\d+)\\]")
  df %>% mutate(i1 = as.integer(idx[, 2]),
                i2 = as.integer(idx[, 3]),
                i3 = as.integer(idx[, 4]))
}

sero_A_lookup <- sero_A_munis %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  arrange(r) %>%
  mutate(i = row_number()) %>%
  select(i, region, Municipality)

# -- 10a. FOI summary ---------------------------------------------
lambda_summary <- fit$summary("lambda") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  select(Municipality, year, mean, sd, q5, q95, rhat, ess_bulk)

cat("High-Rhat lambda (rhat > 1.05):", sum(lambda_summary$rhat > 1.05), "\n")

# -- 10b. Reporting rate summary ----------------------------------
rho_summary <- fit$summary("rho") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  left_join(unified_muni_info %>% select(r, Municipality, co_estado),
            by = "r") %>%
  select(Municipality, co_estado, year, mean, sd, q5, q95, rhat, ess_bulk)

cat("High-Rhat rho (rhat > 1.05):", sum(rho_summary$rhat > 1.05), "\n")

# ══════════════════════════════════════════════════════════════════
# 11. Posterior Predictive Checks
# ══════════════════════════════════════════════════════════════════

# -- 11a. Incidence PPC -------------------------------------------
incidence_pred <- fit$summary("cases_pred") %>%
  parse_idx2() %>%
  mutate(year = years[i2]) %>%
  left_join(n_init_tbl, by = c("i1" = "r")) %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = c("i1" = "r")) %>%
  mutate(
    pred_mean = mean / N_init * 1e5,
    pred_q5   = q5   / N_init * 1e5,
    pred_q95  = q95  / N_init * 1e5
  )

incidence_obs <- cases_agg %>%
  left_join(unified_muni_info %>% select(co_municipio, r, Municipality),
            by = "co_municipio") %>%
  left_join(n_init_tbl, by = "r") %>%
  mutate(incidence = cases / N_init * 1e5)

# -- 11b. Seroprevalence: all municipalities x all years ----------
sero_pop_pred <- fit$summary("pi_pop_full") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  select(Municipality, year, mean, q5, q95) %>%
  rename(prev_mean = mean, prev_q5 = q5, prev_q95 = q95)

# Sero-A observed: aggregated by municipality x survey year
sero_A_obs_annual <- sero_A_agg %>%
  left_join(sero_A_lookup %>% select(region, Municipality), by = "region") %>%
  group_by(Municipality, survey_year) %>%
  summarise(obs_prev = sum(pos) / sum(tested), .groups = "drop") %>%
  rename(year = survey_year) %>%
  mutate(source = "Sero-A (blood donor)")

# Sero-B observed
sero_B_obs_annual <- lit_sero %>%
  mutate(obs_prev = pos / tested, source = "Sero-B (literature)") %>%
  select(Municipality, year = survey_yr, obs_prev, source)

sero_obs_all <- bind_rows(sero_A_obs_annual, sero_B_obs_annual)

# ══════════════════════════════════════════════════════════════════
# 12. Visualization
# ══════════════════════════════════════════════════════════════════

# -- 12a. Incidence PPC -------------------------------------------
ggplot() +
  geom_ribbon(
    data = incidence_pred,
    aes(x = year, ymin = pred_q5, ymax = pred_q95),
    fill = "#4575B4", alpha = 0.2
  ) +
  geom_line(
    data = incidence_pred,
    aes(x = year, y = pred_mean),
    color = "#4575B4", linewidth = 0.7
  ) +
  geom_point(
    data = incidence_obs,
    aes(x = year, y = incidence),
    color = "black", size = 1.2, alpha = 0.8
  ) +
  scale_x_continuous(breaks = seq(2014, 2025, 3)) +
  scale_y_continuous(
    labels = scales::comma_format(),
    limits = c(0, NA)
  ) +
  facet_wrap(~ Municipality, ncol = 5, scales = "free_y") +
  labs(
    title = "Unified Model — Incidence PPC (per 100,000)",
    x     = NULL,
    y     = "Cases per 100,000"
  ) +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

# -- 12b. FOI -----------------------------------------------------
lambda_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(fill = "#D73027", alpha = 0.2) +
  geom_line(color = "#D73027", linewidth = 0.7) +
  scale_x_continuous(breaks = seq(2014, 2025, 3)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  facet_wrap(~ Municipality, ncol = 5) +
  labs(
    title = "Unified Model — Force of Infection (lambda) by Municipality",
    x     = NULL,
    y     = "FOI (lambda)"
  ) +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

# -- 12c. Reporting rate ------------------------------------------
rho_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(fill = "#4DAC26", alpha = 0.2) +
  geom_line(color = "#4DAC26", linewidth = 0.7) +
  scale_x_continuous(breaks = seq(2014, 2025, 3)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  facet_wrap(~ Municipality, ncol = 5) +
  labs(
    title = "Unified Model — Reporting rate (rho) by Municipality",
    x     = NULL,
    y     = "Reporting rate (rho)"
  ) +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

# -- 12d. Seroprevalence: full time series + observed data points -
ggplot() +
  geom_ribbon(
    data = sero_pop_pred,
    aes(x = year, ymin = prev_q5, ymax = prev_q95),
    fill = "tomato", alpha = 0.2
  ) +
  geom_line(
    data = sero_pop_pred,
    aes(x = year, y = prev_mean),
    color = "tomato", linewidth = 0.7
  ) +
  geom_point(
    data = sero_obs_all,
    aes(x = year, y = obs_prev, shape = source, color = source),
    size = 2.5, alpha = 0.9
  ) +
  scale_color_manual(
    values = c(
      "Sero-A (blood donor)" = "#2166AC",
      "Sero-B (literature)"  = "#000000"
    )
  ) +
  scale_shape_manual(
    values = c(
      "Sero-A (blood donor)" = 16,
      "Sero-B (literature)"  = 17
    )
  ) +
  scale_x_continuous(limits = c(2014, 2025), breaks = seq(2014, 2025, 3)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  facet_wrap(~ Municipality, ncol = 5) +
  labs(
    title = "Unified Model — Seroprevalence by Municipality (2014–2025)",
    x     = NULL,
    y     = "Seroprevalence",
    color = NULL,
    shape = NULL
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.text      = element_text(size = 7),
    legend.position = "bottom"
  )
####
# ══════════════════════════════════════════════════════════════════
# Figure: 7 Cohort Municipalities — Case PPC (left) + 
#         Age-specific Seroprevalence 2025 (right)
# ══════════════════════════════════════════════════════════════════

library(patchwork)

# ── 대상 7개 지역 ─────────────────────────────────────────────────
cohort_munis <- sero_A_munis %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  arrange(r)   # i = 1:7 순서 유지

cohort_labels <- cohort_munis$Municipality   # 패널 라벨용

# ── Left: Incidence PPC (7개 지역만) ──────────────────────────────
incidence_pred_7 <- fit$summary("cases_pred") %>%
  parse_idx2() %>%
  rename(r = i1) %>%
  filter(r %in% cohort_munis$r) %>%
  mutate(year = years[i2]) %>%
  left_join(n_init_tbl, by = "r") %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(
    pred_mean = mean / N_init * 1e5,
    pred_q5   = q5   / N_init * 1e5,
    pred_q95  = q95  / N_init * 1e5,
    Municipality = factor(Municipality, levels = cohort_labels)
  )

incidence_obs_7 <- incidence_obs %>%
  filter(r %in% cohort_munis$r) %>%
  mutate(Municipality = factor(Municipality, levels = cohort_labels))

p_left <- ggplot() +
  geom_ribbon(
    data = incidence_pred_7,
    aes(x = year, ymin = pred_q5, ymax = pred_q95),
    fill = "#4575B4", alpha = 0.25
  ) +
  geom_line(
    data = incidence_pred_7,
    aes(x = year, y = pred_mean),
    color = "#4575B4", linewidth = 0.7
  ) +
  geom_point(
    data = incidence_obs_7,
    aes(x = year, y = incidence),
    color = "black", size = 1.2
  ) +
  scale_x_continuous(breaks = c(2014, 2017, 2020, 2023)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 1, scales = "free_y",
             strip.position = "left") +
  labs(
    title = "Case incidence",
    x     = NULL,
    y     = "Cases per 100,000"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.text       = element_text(size = 7.5, face = "bold"),
    strip.placement  = "outside",
    strip.background = element_blank(),
    panel.spacing    = unit(0.4, "lines"),
    plot.title       = element_text(size = 10, hjust = 0.5)
  )

# ── Right: Age-specific seroprevalence 2025 ───────────────────────
# pi_sero_A_full[i, age+1, s]  →  i=1:7, age=0:80, s=3 (2025)

sero_full_2025 <- fit$summary("pi_sero_A_full") %>%
  parse_idx3() %>%
  filter(i3 == 3) %>%              # s=3: 2025
  mutate(
    i_sero = i1,                   # 1:7 cohort index
    age    = i2 - 1L               # age 0–80
  ) %>%
  left_join(sero_A_munis %>%
              mutate(i_sero = row_number()) %>%
              left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
              select(i_sero, Municipality),
            by = "i_sero") %>%
  mutate(Municipality = factor(Municipality, levels = cohort_labels))

# Sero-A observed (2025), aggregated across ages → age-level dots
sero_A_obs_2025 <- sero_A_agg %>%
  filter(survey_year == 2025) %>%
  left_join(sero_A_lookup %>% select(region, Municipality), by = "region") %>%
  mutate(
    obs_prev     = pos / tested,
    Municipality = factor(Municipality, levels = cohort_labels)
  )

p_right <- ggplot() +
  geom_ribbon(
    data = sero_full_2025,
    aes(x = age, ymin = q5, ymax = q95),
    fill = "tomato", alpha = 0.25
  ) +
  geom_line(
    data = sero_full_2025,
    aes(x = age, y = mean),
    color = "tomato", linewidth = 0.7
  ) +
  geom_point(
    data = sero_A_obs_2025,
    aes(x = age_int, y = obs_prev),
    color = "black", size = 0.6, alpha = 0.5
  ) +
  scale_x_continuous(breaks = c(0, 20, 40, 60, 80)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  facet_wrap(~ Municipality, ncol = 1, scales = "fixed") +
  labs(
    title = "Age-specific seroprevalence (2025)",
    x     = "Age (years)",
    y     = "Seroprevalence"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.text       = element_blank(),   # 좌측 패널과 공유하므로 숨김
    panel.spacing    = unit(0.4, "lines"),
    plot.title       = element_text(size = 10, hjust = 0.5)
  )

# ── Combine ────────────────────────────────────────────────────────
p_combined <- p_left + p_right +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(
    title    = "CHIKV Catalytic Model — 7 Cohort Municipalities",
    subtitle = "Left: case incidence PPC (2014–2025) | Right: age-specific seroprevalence posterior (2025)",
    theme    = theme(
      plot.title    = element_text(size = 12, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9,  hjust = 0.5, color = "grey40")
    )
  )

print(p_combined)
####
# ══════════════════════════════════════════════════════════════════
# Figure 1: Case Incidence PPC — 2 rows x 4 cols
# Figure 2: Age-specific Seroprevalence 2025 — 2 rows x 4 cols
# ══════════════════════════════════════════════════════════════════

library(patchwork)

cohort_munis <- sero_A_munis %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  arrange(r)

cohort_labels <- cohort_munis$Municipality

# ── 데이터 준비 ────────────────────────────────────────────────────

incidence_pred_7 <- fit$summary("cases_pred") %>%
  parse_idx2() %>%
  rename(r = i1) %>%
  filter(r %in% cohort_munis$r) %>%
  mutate(year = years[i2]) %>%
  left_join(n_init_tbl, by = "r") %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(
    pred_mean    = mean / N_init * 1e5,
    pred_q5      = q5   / N_init * 1e5,
    pred_q95     = q95  / N_init * 1e5,
    Municipality = factor(Municipality, levels = cohort_labels)
  )

incidence_obs_7 <- incidence_obs %>%
  filter(r %in% cohort_munis$r) %>%
  mutate(Municipality = factor(Municipality, levels = cohort_labels))

sero_full_2025 <- fit$summary("pi_sero_A_full") %>%
  parse_idx3() %>%
  filter(i3 == 3) %>%
  mutate(i_sero = i1, age = i2 - 1L) %>%
  left_join(
    sero_A_munis %>%
      mutate(i_sero = row_number()) %>%
      left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
      select(i_sero, Municipality),
    by = "i_sero"
  ) %>%
  mutate(Municipality = factor(Municipality, levels = cohort_labels))

sero_A_obs_2025 <- sero_A_agg %>%
  filter(survey_year == 2025) %>%
  left_join(sero_A_lookup %>% select(region, Municipality), by = "region") %>%
  mutate(
    obs_prev     = pos / tested,
    Municipality = factor(Municipality, levels = cohort_labels)
  )

# ══════════════════════════════════════════════════════════════════
# Figure 1: Case PPC (fig1) — 기존과 동일
# ══════════════════════════════════════════════════════════════════

fig1_panels <- map(seq_along(cohort_labels), function(idx) {
  muni <- cohort_labels[idx]
  pd   <- incidence_pred_7 %>% filter(Municipality == muni)
  po   <- incidence_obs_7  %>% filter(Municipality == muni)
  
  col_pos <- ((idx - 1) %% 2)
  show_x  <- (idx >= 6)
  show_y  <- (col_pos == 0)
  
  ggplot() +
    geom_ribbon(data = pd,
                aes(x = year, ymin = pred_q5, ymax = pred_q95),
                fill = "#4575B4", alpha = 0.25) +
    geom_line(data = pd,
              aes(x = year, y = pred_mean),
              color = "#4575B4", linewidth = 0.7) +
    geom_point(data = po,
               aes(x = year, y = incidence),
               color = "black", size = 1.5) +
    scale_x_continuous(breaks = c(2014, 2018, 2022, 2025),
                       limits = c(2013.5, 2025.5)) +
    scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
    labs(
      title = muni,
      x     = if (show_x) "Year"              else NULL,
      y     = if (show_y) "Cases per 100,000" else NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title       = element_text(size = 11, face = "bold", hjust = 0.5),
      axis.title       = element_text(size = 11),
      axis.text.x      = element_text(),
      axis.ticks.x     = element_line(),
      panel.grid.minor = element_blank()
    )
})
fig1_panels[[8]] <- plot_spacer()
fig1 <- wrap_plots(fig1_panels, ncol = 2, byrow = TRUE)

# ══════════════════════════════════════════════════════════════════
# Figure 2: Seroprevalence 2025 (fig2) — 점 회색 + 5세 구간 평균선
# ══════════════════════════════════════════════════════════════════

# 5세 구간 평균: 관측 데이터 기준
sero_A_obs_2025_binned <- sero_A_obs_2025 %>%
  mutate(age_bin = floor(age_int / 5) * 5) %>%   # 0,5,10,...,80
  group_by(Municipality, age_bin) %>%
  summarise(
    bin_prev = sum(pos) / sum(tested),
    .groups  = "drop"
  ) %>%
  mutate(
    xmin = age_bin,
    xmax = pmin(age_bin + 5, 80)
  )

fig2_panels <- map(seq_along(cohort_labels), function(idx) {
  muni <- cohort_labels[idx]
  ps   <- sero_full_2025        %>% filter(Municipality == muni)
  po   <- sero_A_obs_2025       %>% filter(Municipality == muni)
  pb   <- sero_A_obs_2025_binned %>% filter(Municipality == muni)
  
  col_pos <- ((idx - 1) %% 2)
  show_x  <- (idx >= 6)
  show_y  <- (col_pos == 0)
  
  ggplot() +
    # 모델 CI ribbon
    geom_ribbon(data = ps,
                aes(x = age, ymin = q5, ymax = q95),
                fill = "tomato", alpha = 0.25) +
    # 모델 평균선
    geom_line(data = ps,
              aes(x = age, y = mean),
              color = "tomato", linewidth = 0.7) +
    # 개별 관측 점 — 연한 회색
    geom_point(data = po,
               aes(x = age_int, y = obs_prev),
               color = "grey70", size = 0.6, alpha = 0.4) +
    # 5세 구간 평균 수평선
    geom_segment(data = pb,
                 aes(x = xmin, xend = xmax,
                     y = bin_prev, yend = bin_prev),
                 color = "black", linewidth = 0.9) +
    scale_x_continuous(breaks = c(0, 20, 40, 60, 80),
                       limits = c(0, 80)) +
    scale_y_continuous(limits = c(0, 1),
                       labels = scales::percent_format(accuracy = 1)) +
    labs(
      title = muni,
      x     = if (show_x) "Age (years)"   else NULL,
      y     = if (show_y) "Seroprevalence" else NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.title       = element_text(size = 11, face = "bold", hjust = 0.5),
      axis.title       = element_text(size = 11),
      axis.text.x      = element_text(),
      axis.ticks.x     = element_line(),
      panel.grid.minor = element_blank()
    )
})
fig2_panels[[8]] <- plot_spacer()
fig2 <- wrap_plots(fig2_panels, ncol = 2, byrow = TRUE)

# ══════════════════════════════════════════════════════════════════
# 개별 저장
# ══════════════════════════════════════════════════════════════════
ggsave("fig_pre_A.pdf", fig1, width = 6,  height = 10, dpi = 300)
ggsave("fig_pre_B.pdf", fig2, width = 6,  height = 10, dpi = 300)

# ══════════════════════════════════════════════════════════════════
# A + B 합친 피규어 (좌: 케이스, 우: 세로)
# ══════════════════════════════════════════════════════════════════
library(patchwork)

fig_combined <- wrap_elements(fig1) + 
  plot_spacer() + 
  wrap_elements(fig2) +
  plot_layout(ncol = 3, widths = c(1, 0.05, 1))

ggsave("fig_pre_AB.pdf", fig_combined, width = 12.5, height = 10, dpi = 300)