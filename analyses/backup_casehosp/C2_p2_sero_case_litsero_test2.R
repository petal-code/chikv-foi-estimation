# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV Catalytic Model — Unified (Model A + Model B)
# FOI prior  : municipality-specific random walk on log scale
# Case model : Negative Binomial with municipality-specific phi
#
# log(lambda[r, 1]) ~ normal(-3, 1)
# log(lambda[r, t]) ~ normal(log(lambda[r, t-1]), sigma[r])  [t >= 2]
# sigma[r]          ~ half_normal(0, 1)
# cases[r, t]       ~ neg_binomial_2(mu_cases[r,t], phi[r])
# phi[r]            ~ exponential(1)
#
# Municipalities : 23 total (union of blood donor + literature)
# FOI            : municipality x year  (R = 23, T = 12)
# Underreporting : municipality-level rho
# Sero A         : blood donor individual data, 7 municipalities
# Sero B         : literature age-band data, 20 municipalities
# Cases          : SINAN notified cases, Negative Binomial likelihood
# ══════════════════════════════════════════════════════════════════

# ── Libraries ─────────────────────────────────────────────────────
library(tidyverse)
library(lubridate)
library(cmdstanr)
library(brpop)

# ══════════════════════════════════════════════════════════════════
# 1. Stan Model
# ══════════════════════════════════════════════════════════════════

stan_code <- "
data {

  // -- Dimensions --------------------------------------------------
  int<lower=1> R;          // total municipalities (23)
  int<lower=1> T;          // number of years (2014-2025 = 12)
  int          year_start; // first calendar year (2014)

  // -- Sero A: blood donor individual data (7 municipalities) ------
  int<lower=1> R_A;
  int<lower=1> A_sero;
  int<lower=1> T_survey;

  array[R_A]                   int<lower=1, upper=R> sero_A_r_idx;
  array[T_survey]              int<lower=1, upper=T> survey_year_idx;
  array[A_sero]                int<lower=0>          ages_sero;
  array[R_A, A_sero, T_survey] int<lower=0>          pos_A;
  array[R_A, A_sero, T_survey] int<lower=0>          tested_A;

  // -- Sero B: literature age-band data ----------------------------
  int<lower=0> N_ref;

  array[N_ref] int<lower=1, upper=R> r_ref;
  array[N_ref] int<lower=0>          age_lo_ref;
  array[N_ref] int<lower=0>          age_hi_ref;
  array[N_ref] int<lower=1, upper=T> survey_yr_ref_idx;
  array[N_ref] int<lower=0>          pos_ref;
  array[N_ref] int<lower=0>          tested_ref;

  // -- Case data and population (all R municipalities) -------------
  array[R, T] int<lower=0> cases;
  vector<lower=0>[R]       N_init;
}

parameters {

  // -- FOI: random walk on log scale (non-centered) ----------------
  // lambda_log_raw[r, 1]   : initial log-FOI
  // lambda_log_raw[r, t>1] : innovations ~ normal(0, sigma[r])
  array[R, T] real            lambda_log_raw;
  // array[R, T] real<upper=1>            lambda_log_raw;
  vector<lower=0>[R]          sigma;   // per-municipality random walk SD

  // -- Negative binomial dispersion (per municipality) -------------
  vector<lower=0>[R]          phi;     // larger phi -> closer to Poisson

  // -- Underreporting factor ---------------------------------------
  vector<lower=0, upper=1>[R] rho;
}

transformed parameters {

  // -- Reconstruct log-FOI via cumulative sum ----------------------
  array[R, T] real lambda_log;
  for (r in 1:R) {
    lambda_log[r, 1] = lambda_log_raw[r, 1];
    for (t in 2:T)
      lambda_log[r, t] = lambda_log[r, t - 1] + lambda_log_raw[r, t];
  }

  // -- Recover lambda on natural scale -----------------------------
  array[R, T] real<lower=0> lambda;
  for (r in 1:R)
    for (t in 1:T)
      lambda[r, t] = exp(lambda_log[r, t]);

  // -- Susceptible population dynamics -----------------------------
  array[R, T] real<lower=0> S;

  for (r in 1:R) {
    S[r, 1] = N_init[r];
    for (t in 2:T)
      S[r, t] = fmax(S[r, t - 1] * exp(-lambda[r, t - 1]), 1.0);
  }

  // -- Expected case counts ----------------------------------------
  array[R, T] real<lower=0> mu_cases;

  for (r in 1:R)
    for (t in 1:T)
      mu_cases[r, t] = fmax(rho[r] * S[r, t] * lambda[r, t], 1e-10);

  // -- Sero A: age-specific seroprevalence (blood donor) -----------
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

  // -- Sero B: age-band averaged seroprevalence (literature) -------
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

  // -- FOI random walk priors --------------------------------------
  sigma ~ normal(0, 1);   // half-normal (sigma > 0 by constraint)

  for (r in 1:R) {
    // lambda_log_raw[r, 1] ~ normal(-3.0, 1.0);   // first year weakly informative
    for (t in 2:T)
      lambda_log_raw[r, t] ~ normal(0.0, sigma[r]);   // innovations
  }

  // -- Negative binomial dispersion prior --------------------------
  phi ~ exponential(1.0);

  // -- Sero A likelihood: age-specific binomial --------------------
  for (i in 1:R_A)
    for (s in 1:T_survey)
      for (a in 1:A_sero)
        if (tested_A[i, a, s] > 0)
          pos_A[i, a, s] ~ binomial(tested_A[i, a, s], pi_sero_A[i, a, s]);

  // -- Sero B likelihood: age-band binomial ------------------------
  for (i in 1:N_ref)
    if (tested_ref[i] > 0)
      pos_ref[i] ~ binomial(tested_ref[i], pi_ref[i]);

  // -- Case likelihood: Negative Binomial --------------------------
  // neg_binomial_2(mu, phi): mean = mu, variance = mu + mu^2 / phi
  for (r in 1:R)
    for (t in 1:T)
      cases[r, t] ~ neg_binomial_2(mu_cases[r, t], phi[r]);
}

generated quantities {

  // -- Sero A posterior predictive ---------------------------------
  array[R_A, A_sero, T_survey] int pos_pred_A;

  for (i in 1:R_A)
    for (s in 1:T_survey)
      for (a in 1:A_sero)
        pos_pred_A[i, a, s] = binomial_rng(tested_A[i, a, s], pi_sero_A[i, a, s]);

  // -- Sero B posterior predictive ---------------------------------
  array[N_ref] int pos_pred_ref;

  for (i in 1:N_ref)
    pos_pred_ref[i] = binomial_rng(tested_ref[i], pi_ref[i]);

  // -- Case posterior predictive -----------------------------------
  array[R, T] real cases_pred;

  for (r in 1:R)
    for (t in 1:T)
      // cases_pred[r, t] = neg_binomial_2_rng(mu_cases[r, t], phi[r]);
      cases_pred[r, t] = mu_cases[r, t];

  // -- Full age range (0-80) seroprevalence for sero-A municipalities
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
}
"

dir.create("models", showWarnings = FALSE)
writeLines(stan_code, "models/chikv_catalytic_unified_rw_nb.stan")
mod <- cmdstan_model("models/chikv_catalytic_unified_rw_nb.stan",
                     force_recompile = TRUE)

# ══════════════════════════════════════════════════════════════════
# 2. Unified Municipality Index
# ══════════════════════════════════════════════════════════════════

unified_muni_info <- tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 410690, 530010
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus",           "Macapá",
    "Fortaleza",       "Juazeiro do Norte", "Quixadá",
    "Águas Belas",     "Cabrobo",           "Paulista",
    "Recife",          "Feira de Santana",  "Juazeiro",
    "Riacháo do Jacuípe", "Salvador",       "Belo Horizonte",
    "Diamantina",      "Rio de Janeiro",    "Ribeirão Preto",
    "São Carlos",      "São José do Rio Preto", "São Paulo",
    "Curitiba",        "Brasília"
  ),
  co_estado = c(
    "AC", "AM", "AP", "CE", "CE", "CE",
    "PE", "PE", "PE", "PE", "BA", "BA",
    "BA", "BA", "MG", "MG", "RJ", "SP",
    "SP", "SP", "SP", "PR", "DF"
  )
) %>%
  mutate(r = row_number())

R_total <- nrow(unified_muni_info)
cat("Total municipalities (R):", R_total, "\n")

sero_A_munis <- tibble(
  co_municipio = c(310620, 410690, 230440, 130260, 261160, 330455, 355030),
  region       = c("BeloHorizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "RiodeJaneiro", "SãoPaulo")
) %>%
  left_join(unified_muni_info %>% select(co_municipio, r), by = "co_municipio") %>%
  arrange(r)

cat("Sero-A municipalities (R_A):", nrow(sero_A_munis), "\n")
cat("sero_A_r_idx:", sero_A_munis$r, "\n")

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
# 4. Sero-A Data (blood donor, 2023/2024/2025)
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

# Time parameters
years        <- 2014:2025
survey_years <- c(2023, 2024, 2025)
year_start   <- min(years)
T            <- length(years)
T_survey     <- length(survey_years)
ages_sero    <- sort(unique(sero_A_agg$age_int))
A_sero       <- length(ages_sero)
R_A          <- nrow(sero_A_munis)

# Build sero-A arrays [R_A, A_sero, T_survey]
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
# 5. Sero-B Data (literature age-band)
# ══════════════════════════════════════════════════════════════════

ref_serodata <- read_csv("data/ref_serodata.csv",
                         locale = locale(encoding = "UTF-8")) %>%
  mutate(
    co_municipio = as.integer(co_municipio),
    age_lo       = as.integer(round(age_lo)),
    age_hi       = as.integer(round(age_hi))
  ) %>%
  filter(
    !is.na(co_municipio),
    !is.na(pos),
    !is.na(tested),
    !is.na(age_lo),
    !is.na(age_hi),
    tested > 0,
    !(age_lo == 0 & age_hi == 0),
    co_municipio != 355030
  )

lit_sero <- ref_serodata %>%
  left_join(unified_muni_info %>% select(co_municipio, r), by = "co_municipio") %>%
  mutate(
    survey_yr     = as.integer(floor(year_model)),
    survey_yr_idx = survey_yr - year_start + 1L
  ) %>%
  filter(
    !is.na(r),
    survey_yr_idx >= 1L,
    survey_yr_idx <= T
  )

N_ref <- nrow(lit_sero)
cat("Sero-B observations (N_ref):", N_ref, "\n")

# ══════════════════════════════════════════════════════════════════
# 6. Case Data (SINAN, all 23 municipalities)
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
    year >= year_start,
    year <= max(years)
  ) %>%
  group_by(co_municipio, year) %>%
  summarise(cases = n(), .groups = "drop")

cat("Total notified cases:", sum(cases_agg$cases), "\n")

# ══════════════════════════════════════════════════════════════════
# 7. Population Data (2014, all 23 municipalities)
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
  warning("Missing 2014 population for: ", paste(missing_pop, collapse = ", "))

N_init_vec <- unified_muni_info %>%
  left_join(N_init_df, by = "co_municipio") %>%
  arrange(r) %>%
  pull(N_init) %>%
  as.numeric()

cat("N_init range:", range(round(N_init_vec)), "\n")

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

stan_data <- list(
  R          = R_total,
  T          = T,
  year_start = year_start,
  
  # Sero-A
  R_A             = R_A,
  A_sero          = A_sero,
  T_survey        = T_survey,
  sero_A_r_idx    = as.array(sero_A_munis$r),
  survey_year_idx = as.array(match(survey_years, years)),
  ages_sero       = as.array(ages_sero),
  pos_A           = pos_A_arr,
  tested_A        = tested_A_arr,
  
  # Sero-B
  N_ref             = N_ref,
  r_ref             = as.array(lit_sero$r),
  age_lo_ref        = as.array(lit_sero$age_lo),
  age_hi_ref        = as.array(lit_sero$age_hi),
  survey_yr_ref_idx = as.array(lit_sero$survey_yr_idx),
  pos_ref           = as.array(as.integer(lit_sero$pos)),
  tested_ref        = as.array(as.integer(lit_sero$tested)),
  
  # Cases + population
  cases  = cases_arr,
  N_init = N_init_vec
)

cat("\nStan data summary:\n")
cat("  R:", R_total, "| T:", T, "| R_A:", R_A,
    "| A_sero:", A_sero, "| T_survey:", T_survey, "\n")
cat("  N_ref:", N_ref, "\n")
cat("  sero_A_r_idx:", stan_data$sero_A_r_idx, "\n")
cat("  survey_year_idx:", stan_data$survey_year_idx, "\n")
cat("  Total sero-A tested:", sum(tested_A_arr),
    "| positive:", sum(pos_A_arr), "\n")
cat("  Total sero-B tested:", sum(lit_sero$tested),
    "| positive:", sum(lit_sero$pos), "\n")
cat("  Total cases:", sum(cases_arr), "\n")

# ══════════════════════════════════════════════════════════════════
# 9. MCMC Sampling
# ══════════════════════════════════════════════════════════════════

init_fn <- function() {
  list(
    lambda_log_raw = cbind(
      matrix(log(0.05), nrow = R_total, ncol = 1),
      matrix(0.0,       nrow = R_total, ncol = T - 1)
    ),
    sigma = rep(0.3, R_total),
    phi   = rep(1.0, R_total),
    rho   = rep(0.05, R_total)
  )
}

fit <- mod$sample(
  data            = stan_data,
  seed            = 42,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 500,
  iter_sampling   = 500,
  refresh         = 100,
  init            = init_fn
)

fit$diagnostic_summary()

# ══════════════════════════════════════════════════════════════════
# 10. Parameter Summaries
# ══════════════════════════════════════════════════════════════════

n_init_tbl <- tibble(r = 1:R_total, N_init = N_init_vec)

# -- 10a. NB dispersion (phi) per municipality ---------------------
phi_summary <- fit$summary("phi") %>%
  mutate(r = row_number()) %>%
  left_join(unified_muni_info %>% select(r, Municipality, co_estado),
            by = "r") %>%
  select(Municipality, co_estado, mean, sd, q5, q95, rhat, ess_bulk)

cat("=== NB dispersion (phi) by municipality ===\n")
print(phi_summary)

# -- 10b. Random walk SD (sigma) per municipality ------------------
sigma_summary <- fit$summary("sigma") %>%
  mutate(r = row_number()) %>%
  left_join(unified_muni_info %>% select(r, Municipality, co_estado),
            by = "r") %>%
  select(Municipality, co_estado, mean, sd, q5, q95, rhat, ess_bulk)

cat("=== Random walk SD (sigma) by municipality ===\n")
print(sigma_summary)

# -- 10c. Underreporting factor (rho) per municipality -------------
rho_summary <- fit$summary("rho") %>%
  mutate(r = row_number()) %>%
  left_join(unified_muni_info %>% select(r, Municipality, co_estado),
            by = "r") %>%
  select(Municipality, co_estado, mean, sd, q5, q95, rhat, ess_bulk)

cat("=== Underreporting factor (rho) by municipality ===\n")
print(rho_summary)

# -- 10d. FOI time series (lambda) ---------------------------------
lambda_summary <- fit$summary("lambda") %>%
  mutate(
    idx  = str_match(variable, "\\[(\\d+),(\\d+)\\]"),
    r    = as.integer(idx[, 2]),
    t    = as.integer(idx[, 3]),
    year = years[t]
  ) %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  select(Municipality, year, mean, sd, q5, q95, rhat, ess_bulk)

cat("High-Rhat lambda (rhat > 1.05):", sum(lambda_summary$rhat > 1.05), "\n")

# ══════════════════════════════════════════════════════════════════
# 11. Visualizations
# ══════════════════════════════════════════════════════════════════

# -- 11a. FOI posterior by year ------------------------------------
lambda_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(alpha = 0.3, fill = "tomato") +
  geom_line(color = "tomato") +
  facet_wrap(~ Municipality, scales = "free_y") +
  labs(title = "Unified Model (RW + NB) — Force of Infection by Municipality",
       y = "FOI (lambda)", x = NULL) +
  theme_bw(base_size = 9)

# -- 11b. NB dispersion (phi) forest plot --------------------------
# Small phi = high over-dispersion; large phi = close to Poisson
phi_summary %>%
  mutate(Municipality = factor(Municipality,
                               levels = Municipality[order(mean)])) %>%
  ggplot(aes(x = Municipality, y = mean, ymin = q5, ymax = q95)) +
  geom_pointrange(color = "darkorange", size = 0.6) +
  coord_flip() +
  labs(title = "NB dispersion (phi) by municipality",
       subtitle = "Small phi = strong over-dispersion; large phi ≈ Poisson",
       x = NULL, y = "phi[r]") +
  theme_bw()

# -- 11c. Random walk SD (sigma) forest plot -----------------------
sigma_summary %>%
  mutate(Municipality = factor(Municipality,
                               levels = Municipality[order(mean)])) %>%
  ggplot(aes(x = Municipality, y = mean, ymin = q5, ymax = q95)) +
  geom_pointrange(color = "steelblue", size = 0.6) +
  coord_flip() +
  labs(title = "Random walk SD (sigma) by municipality",
       subtitle = "Larger sigma = more year-to-year FOI variation",
       x = NULL, y = "sigma[r]") +
  theme_bw()

# -- 11d. Underreporting factor (rho) forest plot ------------------
rho_summary %>%
  mutate(Municipality = factor(Municipality,
                               levels = Municipality[order(mean)])) %>%
  ggplot(aes(x = Municipality, y = mean, ymin = q5, ymax = q95)) +
  geom_pointrange(color = "darkgreen", size = 0.6) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                     limits = c(0, NA)) +
  coord_flip() +
  labs(title = "Underreporting factor (rho) by municipality",
       x = NULL, y = "rho[r]") +
  theme_bw()

# ══════════════════════════════════════════════════════════════════
# 12. Posterior Predictive Checks
# ══════════════════════════════════════════════════════════════════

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

# -- 12a. Sero-A PPC: full age range 0-80 -------------------------
sero_A_pred_full <- fit$summary("pi_sero_A_full") %>%
  parse_idx3() %>%
  left_join(sero_A_lookup, by = c("i1" = "i")) %>%
  mutate(
    age_int     = i2 - 1L,
    survey_year = survey_years[i3]
  )

sero_A_obs <- sero_A_agg %>%
  left_join(sero_A_lookup %>% select(region, Municipality), by = "region") %>%
  mutate(obs_prev = pos / tested)

ggplot(sero_A_pred_full, aes(x = age_int)) +
  geom_ribbon(aes(ymin = q5, ymax = q95), alpha = 0.3, fill = "tomato") +
  geom_line(aes(y = mean), color = "tomato") +
  geom_point(data = sero_A_obs, aes(y = obs_prev), size = 0.8, alpha = 0.6) +
  facet_grid(survey_year ~ Municipality) +
  scale_x_continuous(limits = c(0, 80), breaks = seq(0, 80, 20)) +
  labs(title = "Unified Model (RW + NB) — Sero-A PPC (blood donor)",
       x = "Age", y = "Seroprevalence") +
  theme_bw(base_size = 9)

# -- 12b. Sero-B PPC: literature age-band -------------------------
sero_B_pred <- fit$summary("pos_pred_ref") %>%
  mutate(i = row_number()) %>%
  left_join(
    lit_sero %>%
      mutate(i = row_number()) %>%
      select(-any_of("Municipality")),
    by = "i"
  ) %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(
    obs_prev  = pos / tested,
    pred_mean = mean / tested,
    pred_q5   = q5   / tested,
    pred_q95  = q95  / tested,
    age_label = paste0(age_lo, "–", age_hi)
  )

ggplot(sero_B_pred, aes(x = survey_yr)) +
  geom_pointrange(aes(y = pred_mean, ymin = pred_q5, ymax = pred_q95),
                  color = "tomato", alpha = 0.7, size = 0.4) +
  geom_point(aes(y = obs_prev), color = "black", size = 2) +
  geom_text(aes(y = obs_prev, label = age_label),
            color = "black", size = 2.3, vjust = -0.8) +
  facet_wrap(~ Municipality, scales = "free_y") +
  scale_x_continuous(breaks = seq(2014, 2025, 2)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, NA)) +
  labs(title = "Unified Model (RW + NB) — Sero-B PPC (literature)",
       subtitle = "Labels show age band; error bars are posterior 90% CI",
       x = "Survey year", y = "Seroprevalence") +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

# -- 12c. Incidence PPC (per 100k, all municipalities) ------------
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

ggplot(incidence_obs, aes(x = year)) +
  geom_ribbon(data = incidence_pred,
              aes(ymin = pred_q5, ymax = pred_q95),
              alpha = 0.3, fill = "steelblue") +
  geom_line(data = incidence_pred,
            aes(y = pred_mean), color = "steelblue") +
  geom_point(aes(y = incidence), color = "black", size = 1.2) +
  facet_wrap(~ Municipality, scales = "free_y") +
  labs(title = "Unified Model (RW + NB) — Incidence PPC",
       y = "Cases per 100,000", x = NULL) +
  theme_bw(base_size = 9)

# ══════════════════════════════════════════════════════════════════
# 13. Exploratory: cumulative cases (per 100k) vs seroprevalence
# ══════════════════════════════════════════════════════════════════

all_years_grid <- unified_muni_info %>%
  select(co_municipio, r, Municipality) %>%
  cross_join(tibble(year = years)) %>%
  left_join(cases_agg, by = c("co_municipio", "year")) %>%
  mutate(cases = replace_na(cases, 0L)) %>%
  left_join(n_init_tbl, by = "r") %>%
  arrange(co_municipio, year) %>%
  group_by(co_municipio) %>%
  mutate(cum_cases = cumsum(cases)) %>%
  ungroup()

sero_B_explore <- lit_sero %>%
  select(-any_of("Municipality")) %>%
  mutate(obs_prev  = pos / tested,
         age_label = paste0(age_lo, "–", age_hi)) %>%
  left_join(unified_muni_info %>% select(r, Municipality), by = "r") %>%
  left_join(
    all_years_grid %>% select(co_municipio, year, cum_cases, N_init),
    by = c("co_municipio", "survey_yr" = "year")
  ) %>%
  mutate(cum_cases_per100k = cum_cases / N_init * 1e5)

ggplot(sero_B_explore,
       aes(x = cum_cases_per100k, y = obs_prev, label = age_label)) +
  geom_point(aes(color = factor(survey_yr)), size = 3) +
  geom_text(size = 2.5, vjust = -0.7, hjust = 0.5) +
  facet_wrap(~ Municipality, scales = "free") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_color_viridis_d(name = "Survey year") +
  labs(
    title = "Cumulative reported cases (per 100k) vs seroprevalence by municipality",
    x = "Cumulative cases per 100,000 (up to survey year)",
    y = "Observed seroprevalence"
  ) +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

ggplot(sero_B_explore,
       aes(x = cum_cases_per100k, y = obs_prev,
           color = Municipality, label = age_label)) +
  geom_point(size = 3, alpha = 0.8) +
  geom_text(size = 2.3, vjust = -0.7, show.legend = FALSE) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_color_viridis_d(name = "Municipality") +
  labs(
    title = "Cumulative reported cases (per 100k) vs seroprevalence",
    x = "Cumulative cases per 100,000 (up to survey year)",
    y = "Observed seroprevalence"
  ) +
  theme_bw(base_size = 10) +
  theme(legend.position = "right",
        legend.text = element_text(size = 7))