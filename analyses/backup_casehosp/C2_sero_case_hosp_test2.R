# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV Catalytic Model — v2 NB (Negative Binomial)
#
# - Scope        : 7 sero-cohort municipalities only
# - Years        : 2015–2025 for cases/hosp; S initialized at 2015
# - Age structure: 17 five-year groups, same grid for all data
# - q[a], h[a]   : fixed from national data, max-normalized (max=1)
# - Sero data    : binned into 17 age groups; pi_sero = 1 - S/N_init
# - rho[r,t]     : case underreporting, municipality × year
# - rho_hosp[r]  : hospitalization underreporting, municipality only
# - hosp_valid   : 2015–2016 hospitalization data absent → masked
# - Population   : loaded from pop_all_raw_datasus.rds
# - Likelihood   : Negative Binomial for cases and hosp
#                  (cf. v2 uses Poisson)
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(lubridate)
library(cmdstanr)

# ══════════════════════════════════════════════════════════════════
# 0. Global settings
# ══════════════════════════════════════════════════════════════════

years      <- 2015:2025
year_start <- min(years)   # 2015
T          <- length(years)

age_breaks <- c(0, 5, 10, 15, 20, 25, 30, 35, 40,
                45, 50, 55, 60, 65, 70, 75, 80, Inf)
age_labels <- c("0–4","5–9","10–14","15–19","20–24",
                "25–29","30–34","35–39","40–44",
                "45–49","50–54","55–59","60–64",
                "65–69","70–74","75–79","80+")
A_age <- length(age_labels)   # 17

region_map_df <- data.frame(
  SG_UF_NOT = c("11","12","13","14","15","16","17",
                "21","22","23","24","25","26","27","28","29",
                "50","51","52","53",
                "31","32","33","35",
                "41","42","43"),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MS","MT","GO","DF",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS"),
  stringsAsFactors = FALSE
)

parse_age_years <- function(x) {
  x     <- as.integer(x)
  unit  <- x %/% 1000L
  value <- x  %% 1000L
  case_when(
    unit == 4L ~ value,
    unit == 3L ~ 0L,
    unit == 2L ~ 0L,
    unit == 1L ~ 0L,
    TRUE       ~ NA_integer_
  )
}

# ══════════════════════════════════════════════════════════════════
# 1. Municipality index — 7 cohort municipalities only
# ══════════════════════════════════════════════════════════════════

muni_info <- tibble(
  co_municipio = c(310620, 410690, 230440, 130260, 261160, 330455, 355030),
  Municipality = c("Belo Horizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "Rio de Janeiro", "São Paulo"),
  co_estado    = c("MG", "PR", "CE", "AM", "PE", "RJ", "SP"),
  region_label = c("BeloHorizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "RiodeJaneiro", "SãoPaulo")
) %>%
  mutate(r = row_number())

R <- nrow(muni_info)   # 7

# ══════════════════════════════════════════════════════════════════
# 2. Load SINAN data
# ══════════════════════════════════════════════════════════════════

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

df_all <- df_raw %>%
  filter(CLASSI_FIN == "13", CRITERIO %in% c("1", "2")) %>%
  mutate(
    year         = as.integer(format(as.Date(DT_NOTIFIC), "%Y")),
    age_yrs      = parse_age_years(NU_IDADE_N),
    age_grp      = cut(age_yrs,
                       breaks         = age_breaks,
                       labels         = age_labels,
                       right          = FALSE,
                       include.lowest = TRUE),
    hosp         = (!is.na(HOSPITALIZ) & HOSPITALIZ == 1),
    co_municipio = as.integer(ID_MUNICIP)
  ) %>%
  filter(year >= 2015, year <= 2025, !is.na(age_grp)) %>%
  left_join(region_map_df, by = "SG_UF_NOT")

df_cohort <- df_all %>%
  filter(co_municipio %in% muni_info$co_municipio)

# ══════════════════════════════════════════════════════════════════
# 3. Age multipliers from national data (fixed, max-normalized)
# ══════════════════════════════════════════════════════════════════

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_national_age <- pop_raw %>%
  filter(year == 2015, age_group != "Total") %>%
  mutate(
    age_yrs = case_when(
      age_group == "From 0 to 4 years"     ~ 0L,
      age_group == "From 5 to 9 years"     ~ 5L,
      age_group == "From 10 to 14 years"   ~ 10L,
      age_group == "From 15 to 19 years"   ~ 15L,
      age_group == "From 20 to 24 years"   ~ 20L,
      age_group == "From 25 to 29 years"   ~ 25L,
      age_group == "From 30 to 34 years"   ~ 30L,
      age_group == "From 35 to 39 years"   ~ 35L,
      age_group == "From 40 to 44 years"   ~ 40L,
      age_group == "From 45 to 49 years"   ~ 45L,
      age_group == "From 50 to 54 years"   ~ 50L,
      age_group == "From 55 to 59 years"   ~ 55L,
      age_group == "From 60 to 64 years"   ~ 60L,
      age_group == "From 65 to 69 years"   ~ 65L,
      age_group == "From 70 to 74 years"   ~ 70L,
      age_group == "From 75 to 79 years"   ~ 75L,
      age_group == "From 80 years or more" ~ 80L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(age_yrs)) %>%
  mutate(
    age_grp = cut(age_yrs,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  group_by(age_grp) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

# -- q[a]: case relative risk, max-normalized ---------------------
case_by_age <- df_all %>%
  group_by(age_grp) %>%
  summarise(cases = n(), .groups = "drop") %>%
  left_join(pop_national_age, by = "age_grp") %>%
  mutate(inc = cases / pop)

q_vec <- case_by_age$inc / max(case_by_age$inc, na.rm = TRUE)
names(q_vec) <- age_labels

cat("Case relative risk q[a] (max-normalized):\n")
print(round(q_vec, 4))
cat("Reference age group (q=1):", age_labels[which.max(q_vec)], "\n\n")

# -- h[a]: hospitalization relative risk, max-normalized ----------
hosp_by_age <- df_all %>%
  group_by(age_grp) %>%
  summarise(
    cases  = n(),
    n_hosp = sum(hosp, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(hosp_ratio = n_hosp / cases)

h_vec <- hosp_by_age$hosp_ratio / max(hosp_by_age$hosp_ratio, na.rm = TRUE)
names(h_vec) <- age_labels

cat("Hospitalization relative risk h[a] (max-normalized):\n")
print(round(h_vec, 4))
cat("Reference age group (h=1):", age_labels[which.max(h_vec)], "\n\n")

# ══════════════════════════════════════════════════════════════════
# 4. Case and hospitalization arrays [r, a, t]
# ══════════════════════════════════════════════════════════════════

cases_agg <- df_cohort %>%
  group_by(co_municipio, age_grp, year) %>%
  summarise(cases = n(), .groups = "drop")

hosp_agg <- df_cohort %>%
  filter(hosp) %>%
  group_by(co_municipio, age_grp, year) %>%
  summarise(hosp_count = n(), .groups = "drop")

cases_arr <- array(0L, dim = c(R, A_age, T))
for (k in seq_len(nrow(cases_agg))) {
  r <- match(cases_agg$co_municipio[k], muni_info$co_municipio)
  a <- match(as.character(cases_agg$age_grp[k]), age_labels)
  t <- match(cases_agg$year[k], years)
  if (!anyNA(c(r, a, t)))
    cases_arr[r, a, t] <- cases_agg$cases[k]
}

hosp_arr <- array(0L, dim = c(R, A_age, T))
for (k in seq_len(nrow(hosp_agg))) {
  r <- match(hosp_agg$co_municipio[k], muni_info$co_municipio)
  a <- match(as.character(hosp_agg$age_grp[k]), age_labels)
  t <- match(hosp_agg$year[k], years)
  if (!anyNA(c(r, a, t)))
    hosp_arr[r, a, t] <- hosp_agg$hosp_count[k]
}

# Hospitalization valid years: 2015–2016 absent → masked out
hosp_valid <- as.integer(years >= 2017)

cat("Total cases:", sum(cases_arr),
    "| hospitalizations:", sum(hosp_arr), "\n")
cat("Hosp valid years:", years[hosp_valid == 1], "\n\n")

# ══════════════════════════════════════════════════════════════════
# 5. Sero data — binned into 17 age groups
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

survey_years <- c(2023, 2024, 2025)
T_survey     <- length(survey_years)

sero_individual <- bind_rows(
  map_dfr(muni_info$region_label,
          ~ parse_sero_df(get(paste0("df_", .x, "_Nov23")), .x, 2023)),
  map_dfr(muni_info$region_label,
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun24")), .x, 2024)),
  map_dfr(muni_info$region_label,
          ~ parse_sero_df(get(paste0("df_", .x, "_Jun25")), .x, 2025))
)

sero_binned <- sero_individual %>%
  mutate(
    age_grp = cut(age_int,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  filter(!is.na(age_grp)) %>%
  group_by(region, survey_year, age_grp) %>%
  summarise(pos = sum(sero_pos), tested = n(), .groups = "drop")

pos_sero_arr    <- array(0L, dim = c(R, A_age, T_survey))
tested_sero_arr <- array(0L, dim = c(R, A_age, T_survey))

for (k in seq_len(nrow(sero_binned))) {
  r <- match(sero_binned$region[k],      muni_info$region_label)
  a <- match(as.character(sero_binned$age_grp[k]), age_labels)
  s <- match(sero_binned$survey_year[k], survey_years)
  if (!anyNA(c(r, a, s))) {
    pos_sero_arr[r, a, s]    <- sero_binned$pos[k]
    tested_sero_arr[r, a, s] <- sero_binned$tested[k]
  }
}

cat("Sero total tested:", sum(tested_sero_arr),
    "| positive:", sum(pos_sero_arr), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 6. Population data — age × municipality (S initialization, 2015)
# ══════════════════════════════════════════════════════════════════

N_init_mat <- pop_raw %>%
  filter(year == 2015, age_group != "Total") %>%
  mutate(
    co_municipio = as.integer(code_muni),
    age_yrs = case_when(
      age_group == "From 0 to 4 years"     ~ 0L,
      age_group == "From 5 to 9 years"     ~ 5L,
      age_group == "From 10 to 14 years"   ~ 10L,
      age_group == "From 15 to 19 years"   ~ 15L,
      age_group == "From 20 to 24 years"   ~ 20L,
      age_group == "From 25 to 29 years"   ~ 25L,
      age_group == "From 30 to 34 years"   ~ 30L,
      age_group == "From 35 to 39 years"   ~ 35L,
      age_group == "From 40 to 44 years"   ~ 40L,
      age_group == "From 45 to 49 years"   ~ 45L,
      age_group == "From 50 to 54 years"   ~ 50L,
      age_group == "From 55 to 59 years"   ~ 55L,
      age_group == "From 60 to 64 years"   ~ 60L,
      age_group == "From 65 to 69 years"   ~ 65L,
      age_group == "From 70 to 74 years"   ~ 70L,
      age_group == "From 75 to 79 years"   ~ 75L,
      age_group == "From 80 years or more" ~ 80L,
      TRUE ~ NA_integer_
    )
  ) %>%
  filter(!is.na(age_yrs),
         co_municipio %in% muni_info$co_municipio) %>%
  mutate(
    age_grp = cut(age_yrs,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  left_join(muni_info %>% select(co_municipio, r), by = "co_municipio") %>%
  group_by(r, age_grp) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop") %>%
  arrange(r, age_grp)

N_init_array <- array(0.0, dim = c(R, A_age))
for (k in seq_len(nrow(N_init_mat))) {
  rr <- N_init_mat$r[k]
  aa <- match(as.character(N_init_mat$age_grp[k]), age_labels)
  if (!anyNA(c(rr, aa)))
    N_init_array[rr, aa] <- N_init_mat$pop[k]
}

cat("N_init total (7 cities):", sum(N_init_array), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 7. Stan Model
# ══════════════════════════════════════════════════════════════════

stan_code <- "
data {
  int<lower=1> R;           // municipalities (7)
  int<lower=1> T;           // years
  int<lower=1> A_age;       // age groups (17)
  int          year_start;

  // -- Sero data: binned into A_age groups -----------------------
  int<lower=1> T_survey;
  array[T_survey]           int<lower=1, upper=T> survey_year_idx;
  array[R, A_age, T_survey] int<lower=0>          pos_sero;
  array[R, A_age, T_survey] int<lower=0>          tested_sero;

  // -- Case and hospitalization counts [r, a, t] -----------------
  array[R, A_age, T] int<lower=0> cases;
  array[R, A_age, T] int<lower=0> hosp;

  // -- Hospitalization valid year mask (0: absent, 1: valid) -----
  array[T] int<lower=0, upper=1> hosp_valid;

  // -- Fixed age multipliers (max-normalized, max = 1) -----------
  vector<lower=0, upper=1>[A_age] q;   // case relative risk
  vector<lower=0, upper=1>[A_age] h;   // hospitalization relative risk

  // -- Initial susceptible population [r, a] ---------------------
  matrix<lower=0>[R, A_age] N_init;
}

parameters {
  // -- FOI: independent per municipality x year ------------------
  array[R, T] real<lower=0, upper=1> lambda;

  // -- Case underreporting factor: municipality x year -----------
  array[R, T] real<lower=0, upper=1> rho;
  vector<lower=0>[R] sigma_rho;

  // -- Hospitalization underreporting factor: municipality only --
  vector<lower=0, upper=1>[R] rho_hosp;

  // -- Overdispersion parameters (Negative Binomial) -------------
  vector<lower=0>[R] phi_cases;
  vector<lower=0>[R] phi_hosp;
}

transformed parameters {
  // -- Susceptible pool: S[r, a, t] ------------------------------
  array[R, A_age, T] real<lower=0> S;
  for (r in 1:R) {
    for (a in 1:A_age) {
      S[r, a, 1] = N_init[r, a];
      for (t in 2:T)
        S[r, a, t] = fmax(S[r, a, t-1] * exp(-lambda[r, t-1]), 1.0);
    }
  }

  // -- Seroprevalence: 1 - S/N_init [r, a, t] -------------------
  array[R, A_age, T] real<lower=0, upper=1> pi_sero;
  for (r in 1:R)
    for (a in 1:A_age)
      for (t in 1:T)
        pi_sero[r, a, t] = 1.0 - S[r, a, t] / N_init[r, a];

  // -- Expected case counts [r, a, t] ----------------------------
  array[R, A_age, T] real<lower=0> mu_cases;
  for (r in 1:R)
    for (a in 1:A_age)
      for (t in 1:T)
        mu_cases[r, a, t] = fmax(
          rho[r, t] * q[a] * lambda[r, t] * S[r, a, t],
          1e-10
        );

  // -- Expected hospitalization counts [r, a, t] -----------------
  array[R, A_age, T] real<lower=0> mu_hosp;
  for (r in 1:R)
    for (a in 1:A_age)
      for (t in 1:T)
        mu_hosp[r, a, t] = fmax(
          rho_hosp[r] * h[a] * lambda[r, t] * S[r, a, t],
          1e-10
        );
}

model {
  // -- Rho (case) random walk ------------------------------------
  sigma_rho ~ normal(0, 1);
  for (r in 1:R)
    for (t in 2:T)
      rho[r, t] ~ normal(rho[r, t-1], sigma_rho[r]);

  // -- Overdispersion priors -------------------------------------
  phi_cases ~ normal(0, 10);
  phi_hosp  ~ normal(0, 10);

  // -- Seroprevalence likelihood (binomial) ----------------------
  for (r in 1:R)
    for (s in 1:T_survey)
      for (a in 1:A_age)
        if (tested_sero[r, a, s] > 0)
          pos_sero[r, a, s] ~ binomial(
            tested_sero[r, a, s],
            pi_sero[r, a, survey_year_idx[s]]
          );

  // -- Case likelihood (Negative Binomial) -----------------------
  for (r in 1:R)
    for (a in 1:A_age)
      for (t in 1:T)
        cases[r, a, t] ~ neg_binomial_2(mu_cases[r, a, t], phi_cases[r]);

  // -- Hospitalization likelihood (NegBin, valid years only) -----
  for (r in 1:R)
    for (a in 1:A_age)
      for (t in 1:T)
        if (hosp_valid[t])
          hosp[r, a, t] ~ neg_binomial_2(mu_hosp[r, a, t], phi_hosp[r]);
}

generated quantities {
  // -- Posterior predictive: cases and hosp ----------------------
  array[R, A_age, T] int cases_pred;
  array[R, A_age, T] int hosp_pred;
  for (r in 1:R)
    for (a in 1:A_age)
      for (t in 1:T) {
        cases_pred[r, a, t] = neg_binomial_2_rng(mu_cases[r, a, t], phi_cases[r]);
        hosp_pred[r, a, t]  = neg_binomial_2_rng(mu_hosp[r, a, t],  phi_hosp[r]);
      }

  // -- Sero posterior predictive ---------------------------------
  array[R, A_age, T_survey] int pos_sero_pred;
  for (r in 1:R)
    for (s in 1:T_survey)
      for (a in 1:A_age)
        pos_sero_pred[r, a, s] = (tested_sero[r, a, s] > 0)
          ? binomial_rng(tested_sero[r, a, s],
                         pi_sero[r, a, survey_year_idx[s]])
          : 0;

  // -- True infections [r, t]: sum lambda * S over age groups ----
  array[R, T] real<lower=0> true_infections;
  for (r in 1:R)
    for (t in 1:T) {
      true_infections[r, t] = 0.0;
      for (a in 1:A_age)
        true_infections[r, t] += lambda[r, t] * S[r, a, t];
    }

  // -- Population-weighted seroprevalence per municipality x year
  array[R, T] real<lower=0, upper=1> pi_pop_full;
  for (r in 1:R)
    for (t in 1:T) {
      real num = 0.0;
      real den = 0.0;
      for (a in 1:A_age) {
        num += (1.0 - S[r, a, t] / N_init[r, a]) * N_init[r, a];
        den += N_init[r, a];
      }
      pi_pop_full[r, t] = num / den;
    }
}
"

dir.create("models", showWarnings = FALSE)
writeLines(stan_code, "models/chikv_catalytic_v2_nb.stan")
mod <- cmdstan_model("models/chikv_catalytic_v2_nb.stan", force_recompile = TRUE)

# ══════════════════════════════════════════════════════════════════
# 8. Stan data list
# ══════════════════════════════════════════════════════════════════

stan_data <- list(
  R          = R,
  T          = T,
  A_age      = A_age,
  year_start = year_start,
  
  T_survey        = T_survey,
  survey_year_idx = as.array(match(survey_years, years)),
  pos_sero        = pos_sero_arr,
  tested_sero     = tested_sero_arr,
  
  cases      = cases_arr,
  hosp       = hosp_arr,
  hosp_valid = as.array(hosp_valid),
  
  q      = as.array(q_vec),
  h      = as.array(h_vec),
  
  N_init = N_init_array
)

cat("Stan data summary:\n")
cat("  R:", R, "| T:", T, "| A_age:", A_age, "| T_survey:", T_survey, "\n")
cat("  survey_year_idx:", stan_data$survey_year_idx, "\n")
cat("  hosp_valid:", hosp_valid, "\n")
cat("  Total cases:", sum(cases_arr),
    "| hospitalizations:", sum(hosp_arr), "\n")
cat("  Total sero tested:", sum(tested_sero_arr),
    "| positive:", sum(pos_sero_arr), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 9. MCMC sampling
# ══════════════════════════════════════════════════════════════════

init_fn <- function() {
  list(
    lambda    = matrix(0.05, nrow = R, ncol = T),
    rho       = matrix(0.05, nrow = R, ncol = T),
    sigma_rho = rep(0.1, R),
    rho_hosp  = rep(0.05, R),
    phi_cases = rep(10, R),
    phi_hosp  = rep(10, R)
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
# 10. Summary helpers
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

lambda_summary <- fit$summary("lambda") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  select(Municipality, year, mean, sd, q5, q95, rhat, ess_bulk)

rho_summary <- fit$summary("rho") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  select(Municipality, year, mean, sd, q5, q95, rhat, ess_bulk)

rho_hosp_summary <- fit$summary("rho_hosp") %>%
  mutate(r = as.integer(str_extract(variable, "\\d+"))) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  select(Municipality, mean, sd, q5, q95, rhat, ess_bulk)

cat("High-Rhat lambda (> 1.05):",
    sum(lambda_summary$rhat > 1.05, na.rm = TRUE), "\n")
cat("High-Rhat rho (> 1.05):",
    sum(rho_summary$rhat > 1.05, na.rm = TRUE), "\n")
print(rho_hosp_summary)

# ══════════════════════════════════════════════════════════════════
# 11. Visualization
# ══════════════════════════════════════════════════════════════════

N_total_vec <- rowSums(N_init_array)
n_init_tbl  <- tibble(r = 1:R, N_init_total = N_total_vec)

# -- 11a. Case incidence PPC --------------------------------------
cases_pred_total <- fit$summary("cases_pred") %>%
  parse_idx3() %>%
  rename(r = i1, a = i2, t_idx = i3) %>%
  mutate(year = years[t_idx]) %>%
  group_by(r, year) %>%
  summarise(pred_mean = sum(mean),
            pred_q5   = sum(q5),
            pred_q95  = sum(q95), .groups = "drop") %>%
  left_join(n_init_tbl, by = "r") %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(across(starts_with("pred"), ~ .x / N_init_total * 1e5))

cases_obs_total <- apply(cases_arr, c(1, 3), sum) %>%
  as.data.frame() %>%
  setNames(as.character(years)) %>%
  mutate(r = 1:R) %>%
  pivot_longer(-r, names_to = "year", values_to = "cases") %>%
  mutate(year = as.integer(year)) %>%
  left_join(n_init_tbl, by = "r") %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(incidence = cases / N_init_total * 1e5)

p_case_ppc <- ggplot() +
  geom_ribbon(data = cases_pred_total,
              aes(x = year, ymin = pred_q5, ymax = pred_q95),
              fill = "#4575B4", alpha = 0.25) +
  geom_line(data = cases_pred_total,
            aes(x = year, y = pred_mean),
            color = "#4575B4", linewidth = 0.7) +
  geom_point(data = cases_obs_total,
             aes(x = year, y = incidence),
             color = "black", size = 1.5) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Cases per 100,000")  +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_case_ppc)

# -- 11b. Hospitalization PPC (예측: 전체기간, 관측점: 2017~) -----
hosp_pred_total <- fit$summary("hosp_pred") %>%
  parse_idx3() %>%
  rename(r = i1, a = i2, t_idx = i3) %>%
  mutate(year = years[t_idx]) %>%
  group_by(r, year) %>%
  summarise(pred_mean = sum(mean),
            pred_q5   = sum(q5),
            pred_q95  = sum(q95), .groups = "drop") %>%
  left_join(n_init_tbl, by = "r") %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(across(starts_with("pred"), ~ .x / N_init_total * 1e5))

hosp_obs_total <- apply(hosp_arr, c(1, 3), sum) %>%
  as.data.frame() %>%
  setNames(as.character(years)) %>%
  mutate(r = 1:R) %>%
  pivot_longer(-r, names_to = "year", values_to = "hosp_count") %>%
  mutate(year = as.integer(year)) %>%
  left_join(n_init_tbl, by = "r") %>%
  left_join(muni_info %>% select(r, Municipality), by = "r") %>%
  mutate(hosp_inc = hosp_count / N_init_total * 1e5) %>%
  filter(year >= 2017)   # 관측값은 유효한 연도만

p_hosp_ppc <- ggplot() +
  geom_ribbon(data = hosp_pred_total,   # 전체 기간 예측
              aes(x = year, ymin = pred_q5, ymax = pred_q95),
              fill = "#C51B8A", alpha = 0.25) +
  geom_line(data = hosp_pred_total,
            aes(x = year, y = pred_mean),
            color = "#C51B8A", linewidth = 0.7) +
  geom_point(data = hosp_obs_total,     # 2017~ 관측값만
             aes(x = year, y = hosp_inc),
             color = "black", size = 1.5) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = NULL, y = "Hospitalizations per 100,000") +
  theme_bw(base_size = 11)+
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_hosp_ppc)

# -- 11c. FOI -----------------------------------------------------
FOI_ppc <- lambda_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(fill = "#D73027", alpha = 0.2) +
  geom_line(color = "#D73027", linewidth = 0.7) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024)) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ Municipality, ncol = 4) +
  labs(x = NULL, y = "Force of infection (FOI)") +
  theme(panel.grid.major.x = element_blank())+
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(FOI_ppc)

# -- 11d. Case underreporting factor ------------------------------
rho_ppc <-rho_summary %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(fill = "#4DAC26", alpha = 0.2) +
  geom_line(color = "#4DAC26", linewidth = 0.7) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024)) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ Municipality, ncol = 4) +
  labs(x = NULL, y = "Underreporting factor") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(rho_ppc)

# -- 11e. Seroprevalence PPC (age-group level) --------------------
survey_colors <- c("2023" = "#BCBDDC", "2024" = "#756BB1", "2025" = "#3F007D")

sero_pred_summary <- fit$summary("pos_sero_pred") %>%
  parse_idx3() %>%
  rename(r = i1, a = i2, s = i3) %>%
  mutate(
    Municipality = muni_info$Municipality[r],
    age_grp      = factor(age_labels[a], levels = age_labels),
    survey_year  = survey_years[s]
  ) %>%
  left_join(
    as.data.frame.table(tested_sero_arr, responseName = "tested") %>%
      rename(r = Var1, a = Var2, s = Var3) %>%
      mutate(r = as.integer(r), a = as.integer(a), s = as.integer(s)),
    by = c("r", "a", "s")
  ) %>%
  filter(tested > 0) %>%
  mutate(
    pred_prev_mean = mean / tested,
    pred_prev_q5   = q5   / tested,
    pred_prev_q95  = q95  / tested
  )

sero_obs_binned_plot <- sero_binned %>%
  mutate(
    obs_prev     = pos / tested,
    age_grp      = factor(age_grp, levels = age_labels),
    Municipality = muni_info$Municipality[
      match(region, muni_info$region_label)
    ]
  )

p_sero_ppc <- ggplot() +
  geom_ribbon(
    data = sero_pred_summary,
    aes(x = age_grp,
        ymin = pred_prev_q5, ymax = pred_prev_q95,
        fill = factor(survey_year), group = factor(survey_year)),
    alpha = 0.2
  ) +
  geom_line(
    data = sero_pred_summary,
    aes(x = age_grp, y = pred_prev_mean,
        color = factor(survey_year), group = factor(survey_year)),
    linewidth = 0.7
  ) +
  geom_point(
    data = sero_obs_binned_plot,
    aes(x = age_grp, y = obs_prev,
        color = factor(survey_year), group = factor(survey_year)),
    size = 2.0, shape = 16
  ) +
  scale_color_manual(values = survey_colors, name = "Survey year") +
  scale_fill_manual(values  = survey_colors, name = "Survey year") +
  scale_x_discrete(breaks = age_labels[c(1, 5, 9, 13, 17)]) +
  scale_y_continuous(limits = c(0, 1),
                     labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ Municipality, ncol = 4) +
  labs(x = "Age group", y = "Seroprevalence") +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_sero_ppc)

# -- 11f. Case underreporting factor: 지역별 시계열 분포 ----------
rho_range <- rho_summary %>%
  group_by(Municipality) %>%
  summarise(rho_min = min(q5), rho_max = max(q95), .groups = "drop")

p_rho_range <- ggplot() +
  geom_linerange(
    data = rho_range,
    aes(x = Municipality, ymin = rho_min, ymax = rho_max),
    color = "#4DAC26", linewidth = 3, alpha = 0.3
  ) +
  geom_point(
    data = rho_summary,
    aes(x = Municipality, y = mean),
    color = "#4DAC26", size = 1.5,
    position = position_jitter(width = 0.1, seed = 42)
  ) +
  scale_y_continuous(
    limits = c(0, NA),
    labels = scales::percent_format(accuracy = 0.1)
  ) +
  labs(x     = NULL,
    y     = "Underreporting factor"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_rho_range)

# -- 11g. Hospitalization underreporting factor (rho_hosp) --------
p_rho_hosp <- rho_hosp_summary %>%
  ggplot(aes(x = Municipality, y = mean, ymin = q5, ymax = q95)) +
  geom_pointrange(color = "#F97B2F", size = 0.8) +
  scale_y_continuous(
    limits = c(0, NA),
    labels = scales::percent_format(accuracy = 0.1)
  ) +
  labs(
    x     = NULL,
    y     = "Hospitalization UF"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0),
        axis.text.x        = element_text(angle = 45, hjust = 1))

print(p_rho_hosp)

# -- 11h. Case / True infection ratio (cumulative) ----------------
true_inf_cum <- fit$summary("true_infections") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  group_by(r) %>%
  summarise(
    true_mean = sum(mean),
    true_q5   = sum(q5),
    true_q95  = sum(q95),
    .groups = "drop"
  ) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r")

cases_obs_cum <- apply(cases_arr, 1, sum) %>%
  tibble(r = 1:R, obs_cases = .)

case_infection_ratio_cum <- true_inf_cum %>%
  left_join(cases_obs_cum, by = "r") %>%
  mutate(
    ratio_mean = obs_cases / true_mean,
    ratio_q5   = obs_cases / true_q95,
    ratio_q95  = obs_cases / true_q5
  )

p_case_inf_ratio <- ggplot(case_infection_ratio_cum,
                           aes(x = Municipality,
                               y = ratio_mean,
                               ymin = ratio_q5,
                               ymax = ratio_q95)) +
  geom_pointrange(color = "#4DAC26", size = 0.8) +
  # scale_y_continuous(
  #   limits = c(0, NA),
  #   labels = scales::percent_format(accuracy = 0.1)
  # ) +
  scale_y_log10(
    labels = scales::percent_format(accuracy = 0.1)
  ) +
  labs(
    x     = NULL,
    y     = "Case / True infection ratio"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x        = element_text(angle = 45, hjust = 1)
  )

print(p_case_inf_ratio)

# -- 11i. Cumulative cases by age group: observed vs predicted ----
cases_obs_age <- apply(cases_arr, c(1, 2), sum) %>%
  as.data.frame() %>%
  setNames(age_labels) %>%
  mutate(r = 1:R) %>%
  pivot_longer(-r, names_to = "age_grp", values_to = "obs_cases") %>%
  mutate(age_grp = factor(age_grp, levels = age_labels)) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r")

cases_pred_age <- fit$summary("cases_pred") %>%
  parse_idx3() %>%
  rename(r = i1, a = i2, t_idx = i3) %>%
  group_by(r, a) %>%
  summarise(pred_mean = sum(mean),
            pred_q5   = sum(q5),
            pred_q95  = sum(q95), .groups = "drop") %>%
  mutate(age_grp = factor(age_labels[a], levels = age_labels)) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r")

p_case_age_cum <- ggplot() +
  geom_ribbon(data = cases_pred_age,
              aes(x = age_grp, ymin = pred_q5, ymax = pred_q95,
                  group = 1),
              fill = "#4575B4", alpha = 0.25) +
  geom_line(data = cases_pred_age,
            aes(x = age_grp, y = pred_mean, group = 1),
            color = "#4575B4", linewidth = 0.7) +
  geom_point(data = cases_obs_age,
             aes(x = age_grp, y = obs_cases),
             color = "black", size = 1.5) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = "Age group", y = "Cumulative cases") +
  theme_bw(base_size = 11) +
  theme(strip.text       = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        axis.text.x      = element_text(angle = 90, hjust = 1, size = 7)) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_case_age_cum)

# -- 11j. Cumulative hospitalizations by age group (2017–2025) ----
hosp_pred_age <- fit$summary("hosp_pred") %>%
  parse_idx3() %>%
  rename(r = i1, a = i2, t_idx = i3) %>%
  filter(years[t_idx] >= 2017) %>%
  group_by(r, a) %>%
  summarise(pred_mean = sum(mean),
            pred_q5   = sum(q5),
            pred_q95  = sum(q95), .groups = "drop") %>%
  mutate(age_grp = factor(age_labels[a], levels = age_labels)) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r")

hosp_obs_age <- apply(hosp_arr[, , years >= 2017], c(1, 2), sum) %>%
  as.data.frame() %>%
  setNames(age_labels) %>%
  mutate(r = 1:R) %>%
  pivot_longer(-r, names_to = "age_grp", values_to = "obs_hosp") %>%
  mutate(age_grp = factor(age_grp, levels = age_labels)) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r")

p_hosp_age_cum <- ggplot() +
  geom_ribbon(data = hosp_pred_age,
              aes(x = age_grp, ymin = pred_q5, ymax = pred_q95,
                  group = 1),
              fill = "#C51B8A", alpha = 0.25) +
  geom_line(data = hosp_pred_age,
            aes(x = age_grp, y = pred_mean, group = 1),
            color = "#C51B8A", linewidth = 0.7) +
  geom_point(data = hosp_obs_age,
             aes(x = age_grp, y = obs_hosp),
             color = "black", size = 1.5) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ Municipality, ncol = 4, scales = "free_y") +
  labs(x = "Age group", y = "Cumulative hospitalizations") +
  theme_bw(base_size = 11)  +
  theme(strip.text       = element_text(face = "bold"),
        panel.grid.minor = element_blank(),
        axis.text.x      = element_text(angle = 90, hjust = 1, size = 7)) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_hosp_age_cum)

# -- 11k. Population-weighted seroprevalence time series ----------
sero_pop_summary <- fit$summary("pi_pop_full") %>%
  parse_idx2() %>%
  mutate(r = i1, year = years[i2]) %>%
  left_join(muni_info %>% select(r, Municipality), by = "r")

sero_obs_annual <- sero_binned %>%
  group_by(region, survey_year) %>%
  summarise(obs_prev = sum(pos) / sum(tested), .groups = "drop") %>%
  mutate(Municipality = muni_info$Municipality[
    match(region, muni_info$region_label)
  ])

p_sero_pop <- ggplot() +
  geom_ribbon(data = sero_pop_summary,
              aes(x = year, ymin = q5, ymax = q95),
              fill = "#756BB1", alpha = 0.25) +
  geom_line(data = sero_pop_summary,
            aes(x = year, y = mean),
            color = "#756BB1", linewidth = 0.7) +
  geom_point(data = sero_obs_annual,
             aes(x = survey_year, y = obs_prev),
             color = "#3F007D", size = 2.0) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024)) +
  scale_y_continuous(
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  facet_wrap(~ Municipality, ncol = 4) +
  labs(
    x     = NULL,
    y     = "Seroprevalence"
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.minor   = element_blank(),
        strip.background   = element_blank(),
        strip.text         = element_text(face = "bold", hjust = 0))

print(p_sero_pop)





dir.create("figures", showWarnings = FALSE)

ggsave("figures/catmodel_case_ppc.png",      p_case_ppc,         width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_hosp_ppc.png",      p_hosp_ppc,         width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_foi.png",           FOI_ppc,            width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_rho.png",           rho_ppc,            width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_sero_ppc.png",      p_sero_ppc,         width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_rho_range.png",     p_rho_range,        width = 4, height = 3, dpi = 500)
ggsave("figures/catmodel_rho_hosp.png",      p_rho_hosp,         width = 4, height = 3, dpi = 500)
ggsave("figures/catmodel_case_inf_ratio.png",p_case_inf_ratio,   width = 4, height = 3, dpi = 500)
ggsave("figures/catmodel_case_age_cum.png",  p_case_age_cum,     width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_hosp_age_cum.png",  p_hosp_age_cum,     width = 8, height = 4, dpi = 500)
ggsave("figures/catmodel_sero_pop.png",      p_sero_pop,         width = 8, height = 4, dpi = 500)


