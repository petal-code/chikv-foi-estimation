# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV — Stage 2: National municipality-level estimation
#
# - Prior: IDW from fitted municipalities (Stage 1)
# - Likelihood: Poisson for cases and hosp
# - FOI: truncated exponential(10), [0, 1]
# - rho[t]: log-normal prior, sigma = 0.3
# - rho_hosp: log-normal prior, sigma = 0.1
# - Age multipliers q[a], h[a]: fixed from national data
# - Sero: not used
# - Test run: 10 municipalities
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(lubridate)
library(cmdstanr)

# ══════════════════════════════════════════════════════════════════
# 0. Settings (must match Stage 1)
# ══════════════════════════════════════════════════════════════════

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

hosp_valid <- as.integer(years >= 2017)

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
# 1. Load fixed inputs — compute q[a] and h[a] from national data
# ══════════════════════════════════════════════════════════════════

prior_tbl <- readRDS("data/prior_rho_idw.rds")
cat("Prior table loaded:", nrow(prior_tbl), "municipalities\n")

# ── Load SINAN for age multiplier calculation (national) ----------
df_raw_q <- readRDS("data/case/df_raw_SINAN_CHIKV_2013_2025.rds")

df_all_q <- df_raw_q %>%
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
  filter(year >= 2015, year <= 2025, !is.na(age_grp))

# ── National population 2015 by age group -------------------------
pop_raw_q <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_national_age <- pop_raw_q %>%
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
# Nationwide mean values were used, normalized so that the age group
# with the highest relative risk is set to 1.
case_by_age_q <- df_all_q %>%
  filter(!hosp) %>%
  group_by(age_grp) %>%
  summarise(cases = n(), .groups = "drop") %>%
  left_join(pop_national_age, by = "age_grp") %>%
  mutate(inc = cases / pop)

q_vec <- case_by_age_q$inc / max(case_by_age_q$inc, na.rm = TRUE)
names(q_vec) <- age_labels

# -- h[a]: hospitalization relative risk, max-normalized ----------
hosp_by_age_q <- df_all_q %>%
  group_by(age_grp) %>%
  summarise(cases = n(), n_hosp = sum(hosp), .groups = "drop") %>%
  mutate(hosp_ratio = n_hosp / cases)

h_vec <- hosp_by_age_q$hosp_ratio / max(hosp_by_age_q$hosp_ratio, na.rm = TRUE)
names(h_vec) <- age_labels

cat("q[a] reference age group (q=1):", age_labels[which.max(q_vec)], "\n")
cat("h[a] reference age group (h=1):", age_labels[which.max(h_vec)], "\n\n")

# ══════════════════════════════════════════════════════════════════
# 2. Load SINAN data
# ══════════════════════════════════════════════════════════════════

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
    co_municipio = as.integer(ID_MUNICIP)
  ) %>%
  filter(year >= 2015, year <= 2025, !is.na(age_grp))

muni_case_totals <- df_national %>%
  group_by(co_municipio) %>%
  summarise(total_cases = n(), total_hosp = sum(hosp), .groups = "drop")

cat("Total municipalities with cases:", nrow(muni_case_totals), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 3. Population data
# ══════════════════════════════════════════════════════════════════

pop_raw <- readRDS("data/pop/pop_all_raw_datasus.rds")

pop_2015 <- pop_raw %>%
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

# ══════════════════════════════════════════════════════════════════
# 4. Stan Model — Poisson, log-normal priors, truncated exponential FOI
# ══════════════════════════════════════════════════════════════════

stan_code <- "
data {
  int<lower=1> T;
  int<lower=1> A_age;

  int<lower=0, upper=1> has_hosp;
  array[T] int<lower=0, upper=1> hosp_valid;

  array[A_age, T] int<lower=0> cases;
  array[A_age, T] int<lower=0> hosp;

  vector<lower=0, upper=1>[A_age] q;
  vector<lower=0, upper=1>[A_age] h;

  vector<lower=0>[A_age] N_init;

  // IDW priors (log-scale mean, passed from R)
  real prior_rho_mu;
  real prior_rho_hosp_mu;
}

parameters {
  array[T] real<lower=0, upper=1> lambda;
  array[T] real<lower=0, upper=1> rho;
  real<lower=0, upper=1>          rho_hosp;
}

transformed parameters {
  array[A_age, T] real<lower=0> S;
  for (a in 1:A_age) {
    S[a, 1] = N_init[a];
    for (t in 2:T)
      S[a, t] = S[a, t-1] * exp(-lambda[t-1]);
  }

  array[A_age, T] real<lower=0> mu_cases;
  array[A_age, T] real<lower=0> mu_hosp;
  for (a in 1:A_age)
    for (t in 1:T) {
      mu_cases[a, t] = fmax(
        (rho[t] * q[a] + rho_hosp * h[a]) * lambda[t] * S[a, t],
        1e-10
      );
      mu_hosp[a, t] = fmax(
        rho_hosp * h[a] * lambda[t] * S[a, t],
        1e-10
      );
    }
}

model {
  // -- FOI: truncated exponential(10), [0, 1] --------------------
  for (t in 1:T)
    lambda[t] ~ exponential(10) T[0, 1];

  // -- rho: log-normal, sigma = 0.3 ------------------------------
  for (t in 1:T)
    rho[t] ~ lognormal(prior_rho_mu, 0.3) T[0, 1];

  // -- rho_hosp: log-normal, sigma = 0.1 -------------------------
  rho_hosp ~ lognormal(prior_rho_hosp_mu, 0.1) T[0, 1];

  // -- Case likelihood: Poisson ----------------------------------
  for (a in 1:A_age)
    for (t in 1:T)
      cases[a, t] ~ poisson(mu_cases[a, t]);

  // -- Hosp likelihood: Poisson (valid years only) ---------------
  if (has_hosp) {
    for (a in 1:A_age)
      for (t in 1:T)
        if (hosp_valid[t])
          hosp[a, t] ~ poisson(mu_hosp[a, t]);
  }
}

generated quantities {
  array[A_age, T] int cases_pred;
  array[A_age, T] int hosp_pred;
  for (a in 1:A_age)
    for (t in 1:T) {
      cases_pred[a, t] = poisson_rng(mu_cases[a, t]);
      hosp_pred[a, t]  = poisson_rng(mu_hosp[a, t]);
    }

  array[T] real<lower=0> true_infections;
  for (t in 1:T) {
    true_infections[t] = 0.0;
    for (a in 1:A_age)
      true_infections[t] += lambda[t] * S[a, t];
  }
}
"

dir.create("models", showWarnings = FALSE)
writeLines(stan_code, "models/chikv_national_single.stan")
mod_national <- cmdstan_model("models/chikv_national_single.stan",
                              force_recompile = TRUE)

# ══════════════════════════════════════════════════════════════════
# 5. Helper: parse 2D index
# ══════════════════════════════════════════════════════════════════

parse_idx2_nat <- function(df) {
  idx <- str_match(df$variable, "\\[(\\d+),(\\d+)\\]")
  df %>% mutate(i1 = as.integer(idx[, 2]), i2 = as.integer(idx[, 3]))
}

# ══════════════════════════════════════════════════════════════════
# 6. Helper: build stan data for one municipality
# ══════════════════════════════════════════════════════════════════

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
  
  pop_j <- pop_2015 %>% filter(co_municipio == muni_code)
  N_init_j <- rep(0.0, A_age)
  for (k in seq_len(nrow(pop_j))) {
    a <- match(as.character(pop_j$age_grp[k]), age_labels)
    if (!is.na(a)) N_init_j[a] <- pop_j$pop[k]
  }
  N_init_j <- pmax(N_init_j, 1.0)
  
  prior_j  <- prior_tbl %>% filter(co_municipio == muni_code)
  has_hosp <- as.integer(sum(hosp_arr_j[, hosp_valid == 1]) > 0)
  
  # log-normal mu: log(mean) - sigma^2/2
  # so that the median of the prior equals prior_rho_mean
  prior_rho_mu      <- log(prior_j$prior_rho_mean)      - 0.3^2 / 2
  prior_rho_hosp_mu <- log(prior_j$prior_rho_hosp_mean) - 0.1^2 / 2
  
  list(
    T                 = T,
    A_age             = A_age,
    has_hosp          = has_hosp,
    hosp_valid        = as.array(hosp_valid),
    cases             = cases_arr_j,
    hosp              = hosp_arr_j,
    q                 = as.array(q_vec),
    h                 = as.array(h_vec),
    N_init            = N_init_j,
    prior_rho_mu      = prior_rho_mu,
    prior_rho_hosp_mu = prior_rho_hosp_mu
  )
}

# ══════════════════════════════════════════════════════════════════
# 7. Fit single municipality
# ══════════════════════════════════════════════════════════════════

fit_single <- function(muni_code) {
  cat("Fitting municipality:", muni_code, "\n")
  
  stan_data_j <- tryCatch(
    build_stan_data(muni_code),
    error = function(e) { cat("  Data error:", e$message, "\n"); NULL }
  )
  if (is.null(stan_data_j)) return(NULL)
  
  N_total <- sum(stan_data_j$N_init)
  
  cat("  Cases:", sum(stan_data_j$cases),
      "| Hosp:", sum(stan_data_j$hosp),
      "| has_hosp:", stan_data_j$has_hosp, "\n")
  
  fit_j <- tryCatch(
    mod_national$sample(
      data            = stan_data_j,
      seed            = 42,
      chains          = 4,
      parallel_chains = 4,
      iter_warmup     = 500,
      iter_sampling   = 500,
      refresh         = 0,
      show_messages   = FALSE
    ),
    error = function(e) { cat("  Fit error:", e$message, "\n"); NULL }
  )
  if (is.null(fit_j)) return(NULL)
  
  # -- FOI ----------------------------------------------------------
  lambda_s <- fit_j$summary("lambda") %>%
    mutate(t    = as.integer(str_extract(variable, "\\d+")),
           year = years[t],
           co_municipio = muni_code)
  
  # -- rho (time-varying) ------------------------------------------
  rho_s <- fit_j$summary("rho") %>%
    mutate(t    = as.integer(str_extract(variable, "\\d+")),
           year = years[t],
           co_municipio = muni_code)
  
  # -- rho_hosp -----------------------------------------------------
  rho_hosp_s <- fit_j$summary("rho_hosp") %>%
    mutate(co_municipio = muni_code)
  
  # -- True infections ----------------------------------------------
  true_inf_s <- fit_j$summary("true_infections") %>%
    mutate(t    = as.integer(str_extract(variable, "\\d+")),
           year = years[t],
           co_municipio = muni_code)
  
  # -- Cases PPC (aggregated over age) ------------------------------
  cases_pred_s <- fit_j$summary("cases_pred") %>%
    parse_idx2_nat() %>%
    mutate(a = i1, t = i2, year = years[t]) %>%
    group_by(year) %>%
    summarise(pred_mean = sum(mean), pred_q5 = sum(q5),
              pred_q95  = sum(q95), .groups = "drop") %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  # -- Obs cases (aggregated over age) ------------------------------
  cases_obs_s <- apply(stan_data_j$cases, 2, sum) %>%
    tibble(year = years, obs_cases = .) %>%
    mutate(co_municipio = muni_code,
           incidence    = obs_cases / N_total * 1e5)
  
  # -- Hosp PPC (aggregated over age) -------------------------------
  hosp_pred_s <- fit_j$summary("hosp_pred") %>%
    parse_idx2_nat() %>%
    mutate(a = i1, t = i2, year = years[t]) %>%
    group_by(year) %>%
    summarise(pred_mean = sum(mean), pred_q5 = sum(q5),
              pred_q95  = sum(q95), .groups = "drop") %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  # -- Obs hosp (valid years only) ----------------------------------
  hosp_obs_s <- apply(stan_data_j$hosp, 2, sum) %>%
    tibble(year = years, obs_hosp = .) %>%
    filter(year >= 2017) %>%
    mutate(co_municipio = muni_code,
           hosp_inc     = obs_hosp / N_total * 1e5)
  
  list(
    lambda     = lambda_s,
    rho        = rho_s,
    rho_hosp   = rho_hosp_s,
    true_inf   = true_inf_s,
    cases_pred = cases_pred_s,
    cases_obs  = cases_obs_s,
    hosp_pred  = hosp_pred_s,
    hosp_obs   = hosp_obs_s,
    has_hosp   = stan_data_j$has_hosp,
    diag       = fit_j$diagnostic_summary()
  )
}

# ══════════════════════════════════════════════════════════════════
# 8. Test run: 10 municipalities
# ══════════════════════════════════════════════════════════════════

eligible_munis <- muni_case_totals %>%
  filter(
    co_municipio %in% prior_tbl$co_municipio,
    co_municipio %in% pop_2015$co_municipio,
    total_cases  > 0
  ) %>%
  arrange(desc(total_cases))

cat("Eligible municipalities:", nrow(eligible_munis), "\n")

set.seed(42)
test_munis <- c(
  eligible_munis$co_municipio[1:5],
  sample(eligible_munis$co_municipio[6:nrow(eligible_munis)], 5)
)
cat("Test municipalities:", test_munis, "\n\n")

results_test <- map(test_munis, fit_single)
names(results_test) <- as.character(test_munis)
results_test <- results_test[!sapply(results_test, is.null)]
cat("\nSuccessful fits:", length(results_test), "/", length(test_munis), "\n\n")

# ══════════════════════════════════════════════════════════════════
# 9. Visualization
# ══════════════════════════════════════════════════════════════════

lambda_all     <- map_dfr(results_test, ~ .x$lambda)
rho_all        <- map_dfr(results_test, ~ .x$rho)
rho_hosp_all   <- map_dfr(results_test, ~ .x$rho_hosp)
cases_pred_all <- map_dfr(results_test, ~ .x$cases_pred)
cases_obs_all  <- map_dfr(results_test, ~ .x$cases_obs)
hosp_pred_all  <- map_dfr(results_test, ~ .x$hosp_pred)
hosp_obs_all   <- map_dfr(results_test, ~ .x$hosp_obs)

prior_test <- prior_tbl %>%
  filter(co_municipio %in% as.integer(names(results_test))) %>%
  mutate(co_municipio = factor(co_municipio))

# -- FOI ----------------------------------------------------------
p_test_lambda <- lambda_all %>%
  ggplot(aes(x = year, y = mean, ymin = q5, ymax = q95)) +
  geom_ribbon(fill = "#D73027", alpha = 0.2) +
  geom_line(color = "#D73027", linewidth = 0.7) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::percent_format(accuracy = 1)) +
  facet_wrap(~ co_municipio, ncol = 5, scales = "free_y") +
  labs(title = "Stage 2 test — Force of Infection (lambda)",
       x = NULL, y = "FOI") +
  theme_bw(base_size = 9) +
  theme(strip.text       = element_text(size = 7),
        strip.background = element_blank(),
        panel.grid.minor = element_blank())
print(p_test_lambda)

# -- rho time-series with prior band ------------------------------
p_test_rho_ts <- ggplot() +
  geom_ribbon(
    data = prior_test %>%
      mutate(year = list(range(years))) %>%
      unnest(year),
    aes(x = year,
        ymin = pmax(exp(log(prior_rho_mean) - 0.3^2/2 - 0.3), 0),
        ymax =      exp(log(prior_rho_mean) - 0.3^2/2 + 0.3),
        group = co_municipio),
    fill = "grey70", alpha = 0.3
  ) +
  geom_hline(
    data = prior_test,
    aes(yintercept = prior_rho_mean),
    color = "grey50", linewidth = 0.5, linetype = "dashed"
  ) +
  geom_ribbon(
    data = rho_all %>% mutate(co_municipio = factor(co_municipio)),
    aes(x = year, ymin = q5, ymax = q95),
    fill = "#4DAC26", alpha = 0.2
  ) +
  geom_line(
    data = rho_all %>% mutate(co_municipio = factor(co_municipio)),
    aes(x = year, y = mean),
    color = "#4DAC26", linewidth = 0.7
  ) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::percent_format(accuracy = 0.1)) +
  facet_wrap(~ co_municipio, ncol = 5, scales = "free_y") +
  labs(title = "Stage 2 test — Case underreporting factor (rho, time-varying)",
       subtitle = "Grey band: prior (±1 SD on log scale) | Green: posterior",
       x = NULL, y = "rho") +
  theme_bw(base_size = 9) +
  theme(strip.text       = element_text(size = 7),
        strip.background = element_blank(),
        panel.grid.minor = element_blank())
print(p_test_rho_ts)

# -- rho_hosp vs prior --------------------------------------------
p_test_rho_hosp <- ggplot() +
  geom_linerange(
    data = prior_test,
    aes(x = co_municipio,
        ymin = pmax(exp(log(prior_rho_hosp_mean) - 0.1^2/2 - 0.1), 0),
        ymax =      exp(log(prior_rho_hosp_mean) - 0.1^2/2 + 0.1)),
    color = "grey70", linewidth = 3, alpha = 0.4
  ) +
  geom_point(
    data = prior_test,
    aes(x = co_municipio, y = prior_rho_hosp_mean),
    color = "grey50", size = 3, shape = 17
  ) +
  geom_pointrange(
    data = rho_hosp_all %>% mutate(co_municipio = factor(co_municipio)),
    aes(x = co_municipio, y = mean, ymin = q5, ymax = q95),
    color = "#F97B2F", size = 0.7
  ) +
  scale_y_continuous(limits = c(0, NA),
                     labels = scales::percent_format(accuracy = 0.1)) +
  labs(title = "Hospitalization underreporting factor (rho_hosp) — posterior vs prior",
       subtitle = "Grey: prior (±1 SD on log scale) | Orange: posterior",
       x = "Municipality", y = "rho_hosp") +
  theme_bw(base_size = 9) +
  theme(axis.text.x        = element_text(angle = 45, hjust = 1, size = 7),
        panel.grid.minor   = element_blank(),
        panel.grid.major.x = element_blank())
print(p_test_rho_hosp)

# -- Case PPC -----------------------------------------------------
p_test_case_ppc <- ggplot() +
  geom_ribbon(data = cases_pred_all,
              aes(x = year, ymin = pred_q5, ymax = pred_q95),
              fill = "#4575B4", alpha = 0.25) +
  geom_line(data = cases_pred_all,
            aes(x = year, y = pred_mean),
            color = "#4575B4", linewidth = 0.7) +
  geom_point(data = cases_obs_all,
             aes(x = year, y = incidence),
             color = "black", size = 1.5) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ co_municipio, ncol = 5, scales = "free_y") +
  labs(title = "Stage 2 test — Case incidence PPC (per 100,000)",
       x = NULL, y = "Cases per 100,000") +
  theme_bw(base_size = 9) +
  theme(strip.text       = element_text(size = 7),
        strip.background = element_blank(),
        panel.grid.minor = element_blank())
print(p_test_case_ppc)

# -- Hosp PPC -----------------------------------------------------
p_test_hosp_ppc <- ggplot() +
  geom_ribbon(data = hosp_pred_all,
              aes(x = year, ymin = pred_q5, ymax = pred_q95),
              fill = "#C51B8A", alpha = 0.25) +
  geom_line(data = hosp_pred_all,
            aes(x = year, y = pred_mean),
            color = "#C51B8A", linewidth = 0.7) +
  geom_point(data = hosp_obs_all,
             aes(x = year, y = hosp_inc),
             color = "black", size = 1.5) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
  scale_y_continuous(labels = scales::comma_format(), limits = c(0, NA)) +
  facet_wrap(~ co_municipio, ncol = 5, scales = "free_y") +
  labs(title = "Stage 2 test — Hospitalization PPC (per 100,000)",
       subtitle = "Points: observed (2017–2025)",
       x = NULL, y = "Hospitalizations per 100,000") +
  theme_bw(base_size = 9) +
  theme(strip.text       = element_text(size = 7),
        strip.background = element_blank(),
        panel.grid.minor = element_blank())
print(p_test_hosp_ppc)

# ══════════════════════════════════════════════════════════════════
# 10. Convergence diagnostics
# ══════════════════════════════════════════════════════════════════

cat("\nConvergence summary:\n")
walk2(results_test, names(results_test), function(res, name) {
  cat("  Municipality", name,
      "| max Rhat lambda:", round(max(res$lambda$rhat, na.rm = TRUE), 3),
      "| max Rhat rho:",   round(max(res$rho$rhat,    na.rm = TRUE), 3),
      "| has_hosp:", res$has_hosp, "\n")
})

# ══════════════════════════════════════════════════════════════════
# 11. Case coverage map
# ══════════════════════════════════════════════════════════════════

library(geobr)
library(sf)

muni_geo <- read_municipality(year = 2020, showProgress = FALSE) %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

map_case_status <- muni_geo %>%
  mutate(
    has_cases = co_municipio %in% muni_case_totals$co_municipio,
    status    = if_else(has_cases, "Cases reported", "No cases")
  )

p_case_status_map <- ggplot(map_case_status) +
  geom_sf(aes(fill = status), color = NA) +
  scale_fill_manual(
    values = c("Cases reported" = "#D73027",
               "No cases"       = "grey85"),
    name = NULL
  ) +
  labs(title = "Municipalities with/without reported CHIKV cases (2015–2025)") +
  theme_void(base_size = 11) +
  theme(
    legend.position = "bottom",
    plot.title      = element_text(face = "bold", size = 12)
  )
print(p_case_status_map)