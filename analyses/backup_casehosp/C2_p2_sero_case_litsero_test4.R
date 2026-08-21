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
# Both lambda and rho follow log-scale random walks:
#   log(lambda[r,1]) ~ exponential(1)  (first year)
#   log(lambda[r,t]) ~ normal(log(lambda[r,t-1]), sigma_lambda[r])
#   log(rho[r,1])    ~ exponential(1)  (first year)
#   log(rho[r,t])    ~ normal(log(rho[r,t-1]), sigma_rho[r])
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
  // -- FOI: log-scale random walk (non-centered) ------------------
  array[R, T] real lambda_log_raw;
  vector<lower=0>[R] sigma_lambda;

  // -- Reporting rate: normal random walk -------------------------
  array[R, T] real<lower=0, upper=1> rho;
  vector<lower=0>[R] sigma_rho;
}

transformed parameters {
  // -- Reconstruct log-FOI ----------------------------------------
  array[R, T] real lambda_log;
  for (r in 1:R) {
    lambda_log[r, 1] = lambda_log_raw[r, 1];
    for (t in 2:T)
      lambda_log[r, t] = lambda_log[r, t-1] + lambda_log_raw[r, t];
  }

  // -- lambda on natural scale ------------------------------------
  array[R, T] real<lower=0> lambda;
  for (r in 1:R)
    for (t in 1:T)
      // lambda[r, t] = exp(lambda_log[r, t]);
      lambda[r, t] = fmin(exp(lambda_log[r, t]), 1.0);


  // -- Susceptible population dynamics ----------------------------
  array[R, T] real<lower=0> S;
  for (r in 1:R) {
    S[r, 1] = N_init[r];
    for (t in 2:T)
      S[r, t] = fmax(S[r, t-1] * exp(-lambda[r, t-1]), 1.0);
  }

  // -- Expected case counts ---------------------------------------
  array[R, T] real<lower=0> mu_cases;
  for (r in 1:R)
    for (t in 1:T)
      mu_cases[r, t] = fmax(rho[r, t] * S[r, t] * lambda[r, t], 1e-10);

  // -- Sero A: age-specific seroprevalence ------------------------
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

  // -- Sero B: age-band averaged seroprevalence -------------------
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
  // -- Random walk SDs --------------------------------------------
  sigma_lambda ~ normal(0, 1);
  sigma_rho    ~ normal(0, 1);

  // -- FOI random walk (innovations only, no first-year prior) ----
  for (r in 1:R)
    for (t in 2:T)
      lambda_log_raw[r, t] ~ normal(0.0, sigma_lambda[r]);

  // -- Rho random walk (normal, no first-year prior) --------------
  for (r in 1:R)
    for (t in 2:T)
      rho[r, t] ~ normal(rho[r, t-1], sigma_rho[r]);

  // -- Sero A likelihood ------------------------------------------
  for (i in 1:R_A)
    for (s in 1:T_survey)
      for (a in 1:A_sero)
        if (tested_A[i, a, s] > 0)
          pos_A[i, a, s] ~ binomial(tested_A[i, a, s], pi_sero_A[i, a, s]);

  // -- Sero B likelihood ------------------------------------------
  for (i in 1:N_ref)
    if (tested_ref[i] > 0)
      pos_ref[i] ~ binomial(tested_ref[i], pi_ref[i]);

  // -- Case likelihood --------------------------------------------
  for (r in 1:R)
    for (t in 1:T)
      cases[r, t] ~ poisson(mu_cases[r, t]);
}

generated quantities {
  array[R_A, A_sero, T_survey] int pos_pred_A;
  for (i in 1:R_A)
    for (s in 1:T_survey)
      for (a in 1:A_sero)
        pos_pred_A[i, a, s] = binomial_rng(tested_A[i, a, s], pi_sero_A[i, a, s]);

  array[N_ref] int pos_pred_ref;
  for (i in 1:N_ref)
    pos_pred_ref[i] = binomial_rng(tested_ref[i], pi_ref[i]);

  array[R, T] int cases_pred;
  for (r in 1:R)
    for (t in 1:T)
      cases_pred[r, t] = poisson_rng(mu_cases[r, t]);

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

# ── 6a. 원본 로드 ─────────────────────────────────────────────────
ref_serodata_raw <- read_csv("data/ref_serodata.csv",
                             locale = locale(encoding = "UTF-8")) %>%
  mutate(
    co_municipio = as.integer(co_municipio),
    age_lo       = as.integer(round(age_lo)),
    age_hi       = as.integer(round(age_hi))
  )

# ── 6b. 데이터 정제 ───────────────────────────────────────────────
# [수정 1] 잘못 입력된 지역 코드 수정
#   - São Sebastião가 São Paulo 코드(355030)로 잘못 입력됨
#     → 올바른 코드 355250으로 수정
# [수정 2] 연령 정보가 없는 행 (age_lo=0 & age_hi=0, 또는 NA)
#     → 5–49세로 간주
# [수정 3] year_model 소수점 처리: round() 적용 (x.5 → 다음 연도)
# [수정 4] age_hi > 80 → 80으로 clamp
# [수정 5] 동일 지역+연도에 여러 행 → pos/tested 합산

ref_serodata_clean <- ref_serodata_raw %>%
  # [수정 1] 잘못된 코드 수정
  mutate(co_municipio = if_else(co_municipio == 355030L &
                                  grepl("Sebasti", Municipality),
                                355250L, co_municipio)) %>%
  # [수정 2] 연령 NA 또는 0-0 → 5-49세로 대체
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
  # [수정 3] survey year 결정
  mutate(survey_yr = as.integer(round(year_model))) %>%
  # [수정 4] age_hi clamp
  mutate(age_hi = pmin(age_hi, 80L)) %>%
  # 기본 유효성 필터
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

# ── 6c. municipality 매칭 ─────────────────────────────────────────
sero_b_clean <- ref_serodata_clean %>%
  select(-any_of("Municipality")) %>%
  left_join(unified_muni_info %>% select(co_municipio, Municipality, r),
            by = "co_municipio")

# r이 NA인 행 확인
unmatched <- sero_b_clean %>% filter(is.na(r))
if (nrow(unmatched) > 0) {
  cat("WARNING: unmatched municipalities:\n")
  print(unmatched %>% select(co_municipio, survey_yr, age_lo, age_hi))
}

# ── 6d. 케이스 데이터가 없는 지역 제거 ───────────────────────────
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

# ── 6e. 동일 지역+연도 합산 ───────────────────────────────────────
# 같은 지역+연도에 여러 행이 있으면 age band 관계없이 pos/tested 합산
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

# ── 6f. 정제 후 시각화 확인 ──────────────────────────────────────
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
init_fn <- function() {
  list(
    lambda_log_raw = matrix(log(0.05), nrow = R_total, ncol = T),
    sigma_lambda   = rep(0.1, R_total),
    rho            = matrix(0.05, nrow = R_total, ncol = T),
    sigma_rho      = rep(0.1, R_total)
  )
}

fit <- mod$sample(
  data            = stan_data,
  seed            = 42,
  chains          = 4,
  parallel_chains = 4,
  iter_warmup     = 10000,
  iter_sampling   = 10000,
  refresh         = 100,
  init            = init_fn
)

fit$diagnostic_summary()

# ══════════════════════════════════════════════════════════════════
# 10. Parameter Summaries
# ══════════════════════════════════════════════════════════════════

n_init_tbl <- tibble(r = 1:R_total, N_init = N_init_vec)

# -- 10a. Underreporting factor (rho) time series -----------------
rho_summary <- fit$summary("rho") %>%
  mutate(
    idx  = str_match(variable, "\\[(\\d+),(\\d+)\\]"),
    r    = as.integer(idx[, 2]),
    t    = as.integer(idx[, 3]),
    year = years[t]
  ) %>%
  left_join(unified_muni_info %>% select(r, Municipality, co_estado),
            by = "r") %>%
  select(Municipality, co_estado, year, mean, sd, q5, q95, rhat, ess_bulk)

cat("High-Rhat rho (rhat > 1.05):", sum(rho_summary$rhat > 1.05), "\n")

rho_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(alpha = 0.3) +
  geom_line() +
  facet_wrap(~ Municipality, scales = "free_y") +
  labs(title = "Unified Model — Underreporting factor by Municipality x Year",
       y = "Reporting rate (rho)", x = NULL) +
  theme_bw(base_size = 9)

# -- 10b. FOI time series (lambda) --------------------------------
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

lambda_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(alpha = 0.3) +
  geom_line() +
  facet_wrap(~ Municipality, scales = "free_y") +
  labs(title = "Unified Model — Force of Infection by Municipality",
       y = "FOI (lambda)", x = NULL) +
  theme_bw(base_size = 9)

# ══════════════════════════════════════════════════════════════════
# 11. Posterior Predictive Checks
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

# -- 11a. Sero-A PPC ----------------------------------------------
sero_A_pred_full <- fit$summary("pi_sero_A_full") %>%
  parse_idx3() %>%
  left_join(sero_A_lookup, by = c("i1" = "i")) %>%
  mutate(age_int = i2 - 1L, survey_year = survey_years[i3])

sero_A_obs <- sero_A_agg %>%
  left_join(sero_A_lookup %>% select(region, Municipality), by = "region") %>%
  mutate(obs_prev = pos / tested)

ggplot(sero_A_pred_full, aes(x = age_int)) +
  geom_ribbon(aes(ymin = q5, ymax = q95), alpha = 0.3, fill = "tomato") +
  geom_line(aes(y = mean), color = "tomato") +
  geom_point(data = sero_A_obs, aes(y = obs_prev), size = 0.8, alpha = 0.6) +
  facet_grid(survey_year ~ Municipality) +
  scale_x_continuous(limits = c(0, 80), breaks = seq(0, 80, 20)) +
  labs(title = "Unified Model — Sero-A PPC (blood donor)",
       x = "Age", y = "Seroprevalence") +
  theme_bw(base_size = 9)

# -- 11b. Sero-B PPC ----------------------------------------------
sero_B_pred <- fit$summary("pos_pred_ref") %>%
  mutate(i = row_number()) %>%
  left_join(lit_sero %>% mutate(i = row_number()), by = "i") %>%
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
  labs(title = "Unified Model — Sero-B PPC (literature)",
       subtitle = "Labels show age band; error bars are posterior 90% CI",
       x = "Survey year", y = "Seroprevalence") +
  theme_bw(base_size = 9) +
  theme(strip.text = element_text(size = 7))

# -- 11c. Incidence PPC -------------------------------------------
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
  labs(title = "Unified Model — Incidence PPC",
       y = "Cases per 100,000", x = NULL) +
  theme_bw(base_size = 9)

# -- 11d. Rho time series by municipality -------------------------
rho_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(alpha = 0.3, fill = "darkgreen") +
  geom_line(color = "darkgreen") +
  facet_wrap(~ Municipality, scales = "free_y") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1)) +
  labs(title = "Unified Model — Reporting rate (rho) by Municipality x Year",
       x = NULL, y = "Reporting rate (rho)") +
  theme_bw(base_size = 9)

