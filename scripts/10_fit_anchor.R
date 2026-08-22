library(tidyverse)
library(lubridate)
library(cmdstanr)

years      <- 2015:2025
year_start <- min(years)
T          <- length(years)

age_breaks <- c(0, 5, 10, 15, 20, 25, 30, 35, 40,
                45, 50, 55, 60, 65, 70, 75, 80, Inf)
age_labels <- c("0–4","5–9","10–14","15–19","20–24",
                "25–29","30–34","35–39","40–44",
                "45–49","50–54","55–59","60–64",
                "65–69","70–74","75–79","80+")
A_age <- length(age_labels)

hosp_valid  <- as.integer(years >= 2017)
death_valid <- as.integer(years >= 2015)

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

cohort_muni_info <- tibble(
  co_municipio = c(310620, 410690, 230440, 130260, 261160, 330455, 355030, 510340),
  Municipality = c("Belo Horizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "Rio de Janeiro", "São Paulo", "Cuiabá"),
  region_label = c("BeloHorizonte", "Curitiba", "Fortaleza",
                   "Manaus", "Recife", "RiodeJaneiro", "SãoPaulo", "Cuiabá")
)

unified_muni_info <- tibble(
  co_municipio = c(
    120020, 130260, 160030, 230440, 230730, 231130,
    260060, 260330, 261070, 261160, 291080, 291840,
    292630, 292740, 310620, 312160, 330455, 354340,
    354890, 354980, 355030, 355250, 410690, 530010, 510340
  ),
  Municipality = c(
    "Cruzeiro do Sul", "Manaus",             "Macapá",
    "Fortaleza",       "Juazeiro do Norte",  "Quixadá",
    "Águas Belas",     "Cabrobo",            "Paulista",
    "Recife",          "Feira de Santana",   "Juazeiro",
    "Riacháo do Jacuípe", "Salvador",        "Belo Horizonte",
    "Diamantina",      "Rio de Janeiro",     "Ribeirão Preto",
    "São Carlos",      "São José do Rio Preto", "São Paulo",
    "São Sebastião",   "Curitiba",           "Brasília",       "Cuiabá"
  )
)

df_raw <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

df_national <- df_raw %>%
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
    death        = (!is.na(EVOLUCAO) & EVOLUCAO == 2L),
    co_municipio = as.integer(ID_MUNICIP)
  ) %>%
  filter(year >= 2015, year <= 2025, !is.na(age_grp))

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

case_by_age <- df_national %>%
  filter(!hosp) %>%
  group_by(age_grp) %>%
  summarise(cases = n(), .groups = "drop") %>%
  left_join(pop_national_age, by = "age_grp") %>%
  mutate(inc = cases / pop)

q_vec <- case_by_age$inc / max(case_by_age$inc, na.rm = TRUE)
names(q_vec) <- age_labels

hosp_by_age <- df_national %>%
  group_by(age_grp) %>%
  summarise(cases = n(), n_hosp = sum(hosp), .groups = "drop") %>%
  mutate(hosp_ratio = n_hosp / cases)

h_vec <- hosp_by_age$hosp_ratio / max(hosp_by_age$hosp_ratio, na.rm = TRUE)
names(h_vec) <- age_labels

death_by_age <- df_national %>%
  group_by(age_grp) %>%
  summarise(cases = n(), n_death = sum(death), .groups = "drop") %>%
  mutate(death_ratio = n_death / cases)

d_vec <- death_by_age$death_ratio / max(death_by_age$death_ratio, na.rm = TRUE)
names(d_vec) <- age_labels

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

pop_2015_age <- pop_raw %>%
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
  filter(!is.na(age_yrs)) %>%
  mutate(
    age_grp = cut(age_yrs,
                  breaks         = age_breaks,
                  labels         = age_labels,
                  right          = FALSE,
                  include.lowest = TRUE)
  ) %>%
  group_by(co_municipio, age_grp) %>%
  summarise(pop = sum(pop, na.rm = TRUE), .groups = "drop")

stan_code <- "
data {
  int<lower=1> T;
  int<lower=1> A_age;
  int          year_start;

  int<lower=0, upper=1> has_sero_a;
  int<lower=0, upper=1> has_sero_b;

  array[T] int<lower=0, upper=1> hosp_valid;
  array[T] int<lower=0, upper=1> death_valid;

  array[A_age, T] int<lower=0> cases;
  array[A_age, T] int<lower=0> hosp;
  array[A_age, T] int<lower=0> deaths;

  int<lower=1> T_survey;
  array[T_survey]        int<lower=1, upper=T> survey_year_idx;
  array[A_age, T_survey] int<lower=0>          pos_sero_a;
  array[A_age, T_survey] int<lower=0>          tested_sero_a;

  int<lower=0> N_ref_b;
  array[N_ref_b] int<lower=0>          age_lo_b;
  array[N_ref_b] int<lower=0>          age_hi_b;
  array[N_ref_b] int<lower=1, upper=T> survey_yr_b_idx;
  array[N_ref_b] int<lower=0>          pos_b;
  array[N_ref_b] int<lower=0>          tested_b;

  vector<lower=0, upper=1>[A_age] q;
  vector<lower=0, upper=1>[A_age] h;
  vector<lower=0, upper=1>[A_age] d;
  vector<lower=0>[A_age]          N_init;
}

parameters {
  array[T] real<lower=0, upper=1> lambda;
  array[T] real<lower=0, upper=1> rho;
  real<lower=0, upper=1>          rho_hosp;
  real<lower=0, upper=1>          rho_death;
  real<lower=0>                   phi_cases;
  real<lower=0>                   phi_hosp;
}

transformed parameters {
  array[A_age, T] real<lower=0> S;
  for (a in 1:A_age) {
    S[a, 1] = N_init[a];
    for (t in 2:T)
      S[a, t] = fmax(S[a, t-1] * exp(-lambda[t-1]), 1.0);
  }

  array[A_age, T] real<lower=0, upper=1> pi_sero_a;
  for (a in 1:A_age)
    for (t in 1:T)
      pi_sero_a[a, t] = 1.0 - S[a, t] / N_init[a];

  array[N_ref_b] real<lower=0, upper=1> pi_sero_b;
  for (i in 1:N_ref_b) {
    int ts        = survey_yr_b_idx[i];
    int survey_yr = year_start + ts - 1;
    int n_ages    = age_hi_b[i] - age_lo_b[i] + 1;
    real cum_pi   = 0.0;
    for (a in age_lo_b[i]:age_hi_b[i]) {
      int birth_yr = survey_yr - a;
      int t_birth  = birth_yr - year_start + 1;
      int t_start  = max(1, t_birth);
      real cum_foi = 0.0;
      for (t in t_start:ts)
        cum_foi += lambda[t];
      cum_pi += 1.0 - exp(-cum_foi);
    }
    pi_sero_b[i] = cum_pi / n_ages;
  }

  array[A_age, T] real<lower=0> mu_cases;
  array[A_age, T] real<lower=0> mu_hosp;
  array[A_age, T] real<lower=0> mu_death;
  for (a in 1:A_age)
    for (t in 1:T) {
      mu_cases[a, t] = fmax(rho[t]       * q[a] * lambda[t] * S[a, t], 1e-10);
      mu_hosp[a, t]  = fmax(rho_hosp     * h[a] * lambda[t] * S[a, t], 1e-10);
      mu_death[a, t] = fmax(rho_death    * d[a] * lambda[t] * S[a, t], 1e-10);
    }
}

model {
  phi_cases ~ normal(0, 10);
  phi_hosp  ~ normal(0, 10);

  for (a in 1:A_age)
    for (t in 1:T)
      cases[a, t] ~ neg_binomial_2(mu_cases[a, t], phi_cases);

  for (a in 1:A_age)
    for (t in 1:T)
      if (hosp_valid[t])
        hosp[a, t] ~ neg_binomial_2(mu_hosp[a, t], phi_hosp);

  for (a in 1:A_age)
    for (t in 1:T)
      if (death_valid[t])
        deaths[a, t] ~ poisson(mu_death[a, t]);

  if (has_sero_a) {
    for (s in 1:T_survey)
      for (a in 1:A_age)
        if (tested_sero_a[a, s] > 0)
          pos_sero_a[a, s] ~ binomial(
            tested_sero_a[a, s],
            pi_sero_a[a, survey_year_idx[s]]
          );
  }

  if (has_sero_b) {
    for (i in 1:N_ref_b)
      if (tested_b[i] > 0)
        pos_b[i] ~ binomial(tested_b[i], pi_sero_b[i]);
  }
}

generated quantities {
  array[A_age, T] int cases_pred;
  array[A_age, T] int hosp_pred;
  array[A_age, T] int death_pred;
  for (a in 1:A_age)
    for (t in 1:T) {
      cases_pred[a, t] = neg_binomial_2_rng(mu_cases[a, t], phi_cases);
      hosp_pred[a, t]  = neg_binomial_2_rng(mu_hosp[a, t],  phi_hosp);
      death_pred[a, t] = poisson_rng(mu_death[a, t]);
    }

  array[A_age, T_survey] int pos_sero_a_pred;
  for (s in 1:T_survey)
    for (a in 1:A_age)
      pos_sero_a_pred[a, s] = (has_sero_a && tested_sero_a[a, s] > 0)
        ? binomial_rng(tested_sero_a[a, s], pi_sero_a[a, survey_year_idx[s]])
        : 0;

  array[N_ref_b] int pos_sero_b_pred;
  for (i in 1:N_ref_b)
    pos_sero_b_pred[i] = (has_sero_b && tested_b[i] > 0)
      ? binomial_rng(tested_b[i], pi_sero_b[i])
      : 0;

  array[T] real<lower=0> true_infections;
  for (t in 1:T) {
    true_infections[t] = 0.0;
    for (a in 1:A_age)
      true_infections[t] += lambda[t] * S[a, t];
  }

  array[T] real<lower=0, upper=1> pi_pop_full;
  for (t in 1:T) {
    real num = 0.0;
    real den = 0.0;
    for (a in 1:A_age) {
      num += pi_sero_a[a, t] * N_init[a];
      den += N_init[a];
    }
    pi_pop_full[t] = num / den;
  }

  array[A_age] int cases_cum_age;
  array[A_age] int hosp_cum_age;
  array[A_age] int death_cum_age;
  for (a in 1:A_age) {
    cases_cum_age[a] = 0;
    hosp_cum_age[a]  = 0;
    death_cum_age[a] = 0;
    for (t in 1:T) {
      cases_cum_age[a] += neg_binomial_2_rng(mu_cases[a, t], phi_cases);
      if (hosp_valid[t])
        hosp_cum_age[a]  += neg_binomial_2_rng(mu_hosp[a, t],  phi_hosp);
      if (death_valid[t])
        death_cum_age[a] += poisson_rng(mu_death[a, t]);
    }
  }
}
"

dir.create("models", showWarnings = FALSE)
writeLines(stan_code, "models/cat_C2.stan")
mod <- cmdstan_model("models/cat_C2.stan", force_recompile = TRUE)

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
  
  hosp_j <- df_national %>%
    filter(co_municipio == muni_code, hosp) %>%
    group_by(age_grp, year) %>%
    summarise(n = n(), .groups = "drop")
  
  hosp_arr_j <- array(0L, dim = c(A_age, T))
  for (k in seq_len(nrow(hosp_j))) {
    a <- match(as.character(hosp_j$age_grp[k]), age_labels)
    t <- match(hosp_j$year[k], years)
    if (!anyNA(c(a, t))) hosp_arr_j[a, t] <- hosp_j$n[k]
  }
  
  death_j <- df_national %>%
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
    ratio_case_death_mean = mean(ratio_case_death_draws),
    ratio_case_death_q5   = quantile(ratio_case_death_draws, 0.05),
    ratio_case_death_q95  = quantile(ratio_case_death_draws, 0.95),
    ratio_hosp_death_mean = mean(ratio_hosp_death_draws),
    ratio_hosp_death_q5   = quantile(ratio_hosp_death_draws, 0.05),
    ratio_hosp_death_q95  = quantile(ratio_hosp_death_draws, 0.95)
  )
  
  lambda_s <- fit_j$summary("lambda") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  rho_s <- fit_j$summary("rho") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  rho_hosp_s <- fit_j$summary("rho_hosp") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name)
  
  rho_death_s <- fit_j$summary("rho_death") %>%
    mutate(co_municipio = muni_code, Municipality = muni_name)
  
  true_inf_s <- fit_j$summary("true_infections") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code,
           Municipality = muni_name)
  
  pi_pop_s <- fit_j$summary("pi_pop_full") %>%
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
      pred_q95    = apply(draws_t, 2, quantile, 0.95)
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
  
  cases_cum_age_s <- fit_j$summary("cases_cum_age") %>%
    mutate(a = as.integer(str_extract(variable, "\\d+")),
           age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  hosp_cum_age_s <- fit_j$summary("hosp_cum_age") %>%
    mutate(a = as.integer(str_extract(variable, "\\d+")),
           age_grp = factor(age_labels[a], levels = age_labels),
           co_municipio = muni_code, Municipality = muni_name)
  
  death_cum_age_s <- fit_j$summary("death_cum_age") %>%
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
    fit_j$summary("pos_sero_a_pred") %>%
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
             pred_prev_q95    = q95    / tested)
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
    diag            = fit_j$diagnostic_summary()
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

muni_hosp_summary <- df_national %>%
  filter(hosp, year >= 2017,
         co_municipio %in% unified_muni_info$co_municipio) %>%
  group_by(co_municipio) %>%
  summarise(n_hosp = n(), .groups = "drop")

muni_death_summary <- df_national %>%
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
saveRDS(results, "results/chikv_results.rds")