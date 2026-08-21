# ══════════════════════════════════════════════════════════════════
# Brazil CHIKV — Stage 2: National municipality-level estimation
#
# - Prior: IDW from fitted municipalities (Stage 1)
# - Likelihood: Poisson for cases and hosp (all municipalities)
# - FOI: truncated exponential(100), [0, 1]
# - rho[t]: log-normal prior, sigma = 0.3
# - rho_hosp: log-normal prior, sigma = 0.1
# - w_hosp: municipality-specific, cases/hosp ratio (1.0 if hosp = 0)
# - Age multipliers q[a], h[a]: fixed from national data
# - Sero: not used
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(lubridate)
library(cmdstanr)
library(parallel)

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
# 4. Stan Model
# ══════════════════════════════════════════════════════════════════

stan_code <- "
data {
  int<lower=1> T;
  int<lower=1> A_age;

  array[T] int<lower=0, upper=1> hosp_valid;

  array[A_age, T] int<lower=0> cases;
  array[A_age, T] int<lower=0> hosp;

  vector<lower=0, upper=1>[A_age] q;
  vector<lower=0, upper=1>[A_age] h;

  vector<lower=0>[A_age] N_init;

  real prior_rho_mu;
  real prior_rho_hosp_mu;

  real<lower=0> w_hosp;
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
  // -- FOI: truncated exponential(100), [0, 1] -------------------
  for (t in 1:T)
    lambda[t] ~ exponential(10) T[0, 1];

  // -- rho: log-normal, sigma = 0.3 ------------------------------
  for (t in 1:T)
    rho[t] ~ lognormal(prior_rho_mu, 0.3) T[0, 1];

  // -- rho_hosp: log-normal, sigma = 0.1 -------------------------
  rho_hosp ~ lognormal(prior_rho_hosp_mu, 0.1) T[0, 1];

  // -- Case likelihood: Poisson (weight = 1) ---------------------
  for (a in 1:A_age)
    for (t in 1:T)
      target += poisson_lpmf(cases[a, t] | mu_cases[a, t]);

  // -- Hosp likelihood: Poisson (weight = w_hosp) ----------------
  // hosp = 0이면 Poisson(0|mu) = -mu 로 mu를 0쪽으로 당김
  for (a in 1:A_age)
    for (t in 1:T)
      if (hosp_valid[t])
        target += w_hosp * poisson_lpmf(hosp[a, t] | mu_hosp[a, t]);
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
  
  prior_j <- prior_tbl %>% filter(co_municipio == muni_code)
  
  # -- w_hosp: cases/hosp 비율로 likelihood 스케일 통일 -----------
  # hosp = 0인 municipality는 1.0 (likelihood는 포함, 0으로 피팅)
  # total_hosp_valid <- sum(hosp_arr_j[, hosp_valid == 1])
  # w_hosp <- if (total_hosp_valid > 0) {
  #   sum(cases_arr_j) / total_hosp_valid
  # } else {
  #   1.0
  # }
  w_hosp <- 100.0
  
  prior_rho_mu      <- log(prior_j$prior_rho_mean)      - 0.3^2 / 2
  prior_rho_hosp_mu <- log(prior_j$prior_rho_hosp_mean) - 0.1^2 / 2
  
  list(
    T                 = T,
    A_age             = A_age,
    hosp_valid        = as.array(hosp_valid),
    cases             = cases_arr_j,
    hosp              = hosp_arr_j,
    q                 = as.array(q_vec),
    h                 = as.array(h_vec),
    N_init            = N_init_j,
    prior_rho_mu      = prior_rho_mu,
    prior_rho_hosp_mu = prior_rho_hosp_mu,
    w_hosp            = w_hosp
  )
}

# ══════════════════════════════════════════════════════════════════
# 7. Fit single municipality
# ══════════════════════════════════════════════════════════════════

fit_single_parallel <- function(muni_code, n_cores = N_CORES_PER_FIT) {
  cat("Fitting municipality:", muni_code, "\n")
  
  stan_data_j <- tryCatch(
    build_stan_data(muni_code),
    error = function(e) { cat("  Data error:", e$message, "\n"); NULL }
  )
  if (is.null(stan_data_j)) return(NULL)
  
  N_total <- sum(stan_data_j$N_init)
  cat("  Cases:", sum(stan_data_j$cases),
      "| Hosp:", sum(stan_data_j$hosp),
      "| w_hosp:", round(stan_data_j$w_hosp, 1), "\n")
  
  fit_j <- tryCatch(
    mod_national$sample(
      data            = stan_data_j,
      seed            = 42,
      chains          = 4,
      parallel_chains = n_cores,
      iter_warmup     = 500,
      iter_sampling   = 500,
      refresh         = 0,
      show_messages   = FALSE
    ),
    error = function(e) { cat("  Fit error:", e$message, "\n"); NULL }
  )
  if (is.null(fit_j)) return(NULL)
  
  lambda_s <- fit_j$summary("lambda") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code)
  
  rho_s <- fit_j$summary("rho") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code)
  
  rho_hosp_s <- fit_j$summary("rho_hosp") %>%
    mutate(co_municipio = muni_code)
  
  true_inf_s <- fit_j$summary("true_infections") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code)
  
  cases_pred_s <- fit_j$summary("cases_pred") %>%
    parse_idx2_nat() %>%
    mutate(a = i1, t = i2, year = years[t]) %>%
    group_by(year) %>%
    summarise(pred_mean = sum(mean), pred_q5 = sum(q5),
              pred_q95  = sum(q95), .groups = "drop") %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  cases_obs_s <- apply(stan_data_j$cases, 2, sum) %>%
    tibble(year = years, obs_cases = .) %>%
    mutate(co_municipio = muni_code,
           incidence    = obs_cases / N_total * 1e5)
  
  hosp_pred_s <- fit_j$summary("hosp_pred") %>%
    parse_idx2_nat() %>%
    mutate(a = i1, t = i2, year = years[t]) %>%
    group_by(year) %>%
    summarise(pred_mean = sum(mean), pred_q5 = sum(q5),
              pred_q95  = sum(q95), .groups = "drop") %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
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
    w_hosp     = stan_data_j$w_hosp,
    diag       = fit_j$diagnostic_summary()
  )
}

# ══════════════════════════════════════════════════════════════════
# 8. Full national run — parallelized across municipalities
# ══════════════════════════════════════════════════════════════════

eligible_munis_full <- muni_case_totals %>%
  filter(
    co_municipio %in% prior_tbl$co_municipio,
    co_municipio %in% pop_2015$co_municipio,
    total_cases >= 1
  ) %>%
  arrange(desc(total_cases))

cat("Eligible municipalities:", nrow(eligible_munis_full), "\n\n")

target_munis_full <- eligible_munis_full$co_municipio

N_CORES_PER_FIT <- 2
N_MUNI_PARALLEL <- 32

chunk_size <- N_MUNI_PARALLEL
n_chunks   <- ceiling(length(target_munis_full) / chunk_size)
dir.create("results", showWarnings = FALSE)
dir.create("results/chunks", showWarnings = FALSE)

cl <- makeCluster(N_MUNI_PARALLEL)

clusterEvalQ(cl, {
  library(tidyverse)
  library(cmdstanr)
})
clusterExport(cl, varlist = c(
  "fit_single_parallel", "build_stan_data",
  "mod_national", "df_national", "pop_2015", "prior_tbl",
  "years", "year_start", "T", "A_age",
  "age_breaks", "age_labels", "hosp_valid",
  "q_vec", "h_vec",
  "N_CORES_PER_FIT", "parse_idx2_nat"
))

results_full <- list()

for (chunk_idx in seq_len(n_chunks)) {
  
  chunk_start <- (chunk_idx - 1) * chunk_size + 1
  chunk_end   <- min(chunk_idx * chunk_size, length(target_munis_full))
  chunk_munis <- target_munis_full[chunk_start:chunk_end]
  
  cat(sprintf("\n── Chunk %d / %d  (municipalities %d–%d) ──\n",
              chunk_idx, n_chunks, chunk_start, chunk_end))
  
  chunk_results <- parLapply(
    cl,
    chunk_munis,
    function(mc) tryCatch(
      fit_single_parallel(mc, n_cores = N_CORES_PER_FIT),
      error = function(e) {
        cat("  Unexpected error for", mc, ":", e$message, "\n")
        NULL
      }
    )
  )
  names(chunk_results) <- as.character(chunk_munis)
  chunk_results <- chunk_results[!sapply(chunk_results, is.null)]
  
  saveRDS(chunk_results,
          sprintf("results/chunks/chunk_%03d.rds", chunk_idx))
  cat(sprintf("  Saved chunk %d (%d fits)\n",
              chunk_idx, length(chunk_results)))
  
  results_full <- c(results_full, chunk_results)
}

stopCluster(cl)

cat("\nSuccessful fits:", length(results_full), "/",
    length(target_munis_full), "\n\n")

saveRDS(results_full, "results/chikv_national_full.rds")
cat("Full results saved to results/chikv_national_full.rds\n")




####################################################################################
# ══════════════════════════════════════════════════════════════════
# Visualization: calibration plot (cases / hosp, faceted)
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(scales)

# ── 지역 매핑 ─────────────────────────────────────────────────────

uf_map <- tibble(
  uf_code = c(11,12,13,14,15,16,17,
              21,22,23,24,25,26,27,28,29,
              31,32,33,35,
              41,42,43,
              50,51,52,53),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF")
)

region_map <- tibble(
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF"),
  region = c(rep("North",        7),
             rep("Northeast",    9),
             rep("Southeast",    4),
             rep("South",        3),
             rep("Central-West", 4))
)

region_colors <- c(
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
)

valid_years <- years[years >= 2017]

# ── plot_df 생성 ───────────────────────────────────────────────────

plot_df <- map_dfr(results_full, function(res) {
  mc <- res$cases_obs$co_municipio[1]
  
  N_total <- res$cases_obs %>%
    filter(obs_cases > 0) %>%
    summarise(N = mean(obs_cases / incidence * 1e5)) %>%
    pull(N)
  
  # cases: 전체 기간 (2015~2025)
  obs_per100k <- sum(res$cases_obs$obs_cases) / N_total * 1e5 / length(years)
  pred_mean   <- mean(res$cases_pred$pred_mean)
  pred_lo     <- mean(res$cases_pred$pred_q5)
  pred_hi     <- mean(res$cases_pred$pred_q95)
  
  # hosp: 2017~2025
  obs_hosp_per100k <- sum(res$hosp_obs$obs_hosp) / N_total * 1e5 /
    length(valid_years)
  hosp_pred_valid  <- res$hosp_pred %>% filter(year >= 2017)
  hosp_pred_mean   <- mean(hosp_pred_valid$pred_mean)
  hosp_pred_lo     <- mean(hosp_pred_valid$pred_q5)
  hosp_pred_hi     <- mean(hosp_pred_valid$pred_q95)
  
  tibble(
    co_municipio     = mc,
    obs_per100k      = obs_per100k,
    pred_mean        = pred_mean,
    pred_lo          = pred_lo,
    pred_hi          = pred_hi,
    obs_hosp_per100k = obs_hosp_per100k,
    hosp_pred_mean   = hosp_pred_mean,
    hosp_pred_lo     = hosp_pred_lo,
    hosp_pred_hi     = hosp_pred_hi
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state")

cat("plot_df rows:", nrow(plot_df), "\n")
cat("region NA:", sum(is.na(plot_df$region)), "\n")

# ── long format 변환 ───────────────────────────────────────────────

plot_df_long <- bind_rows(
  plot_df %>% transmute(
    co_municipio, region,
    type     = "Case",
    obs      = obs_per100k,
    pred_mean = pred_mean,
    pred_lo  = pred_lo,
    pred_hi  = pred_hi
  ),
  plot_df %>% transmute(
    co_municipio, region,
    type     = "Hospitalization",
    obs      = obs_hosp_per100k,
    pred_mean = hosp_pred_mean,
    pred_lo  = hosp_pred_lo,
    pred_hi  = hosp_pred_hi
  )
) %>%
  mutate(type = factor(type, levels = c("Case", "Hospitalization")))

# ── calibration plot ───────────────────────────────────────────────

p_calib <- ggplot(plot_df_long) +
  geom_abline(slope = 1, intercept = 0,
              color = "grey40", linewidth = 0.5, linetype = "dashed") +
  geom_linerange(
    aes(x = obs, ymin = pred_lo, ymax = pred_hi, color = region),
    alpha = 0.25, linewidth = 0.4
  ) +
  geom_point(
    aes(x = obs, y = pred_mean, color = region),
    size = 0.8, alpha = 0.8
  ) +
  scale_color_manual(values = region_colors, name = "Region") +
  facet_wrap(~ type, scales = "free") +
  labs(
    x        = "Observed (per 100,000, annual average)",
    y        = "Model mean (per 100,000, annual average)"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor  = element_blank(),
    strip.background  = element_blank(),
    strip.text        = element_text(face = "bold"),
    legend.position   = "bottom"
  ) +
  guides(color = guide_legend(
    override.aes = list(size = 3, alpha = 1, linewidth = 0)
  ))

# print(p_calib)
ggsave("figures/c4_case/hospfit_2.png", p_calib, width = 8, height = 4, dpi = 500)


##
library(sf)
library(viridis)

years <- 2015:2025

muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

foi_summary <- map_dfr(results_full, function(res) {
  tibble(
    co_municipio = res$lambda$co_municipio[1],
    foi_mean     = mean(res$lambda$mean),
    foi_q5       = mean(res$lambda$q5),
    foi_q95      = mean(res$lambda$q95)
  )
})

cat("FOI summary rows:", nrow(foi_summary), "\n")
cat("Fitted:    ", sum(!is.na(foi_summary$foi_mean)), "\n")
cat("Not fitted:", nrow(muni_geo) - nrow(foi_summary), "\n")

map_foi <- muni_geo %>%
  left_join(foi_summary, by = "co_municipio")

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm")
  )

p_map_foi <- ggplot(map_foi) +
  geom_sf(aes(fill = foi_mean), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "Mean FOI",
    trans    = "log10",
    na.value = "grey85",
    labels   = percent_format(accuracy = 0.01)
  ) +
  theme_map

ggsave("figures/c4_case/map_foi_mean.png", p_map_foi, width = 6, height = 4, dpi = 500)


library(gganimate)

# 연도별 FOI 추출
foi_annual <- map_dfr(results_full, function(res) {
  res$lambda %>%
    select(co_municipio, year, foi_mean = mean, foi_q5 = q5, foi_q95 = q95)
})

# 연도별 지도 join
map_foi_annual <- muni_geo %>%
  cross_join(tibble(year = years)) %>%   # 모든 municipality × 연도 조합
  left_join(foi_annual, by = c("co_municipio", "year"))

# 애니메이션
p_map_foi_anim <- ggplot(map_foi_annual) +
  geom_sf(aes(fill = foi_mean), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "plasma",
    name     = "FOI",
    trans    = "log10",
    na.value = "grey85",
    labels   = percent_format(accuracy = 0.01)
  ) +
  labs(
    title    = "Annual force of infection (FOI) — {current_frame}",
  ) +
  theme_map +
  theme(legend.position = "none",
        plot.title      = element_text(hjust = 0.5, face = "bold", size = 13)) +
  transition_manual(year)

anim <- animate(
  p_map_foi_anim,
  nframes  = length(years),
  fps      = 1,           # 초당 2프레임 → 연도당 0.5초
  width    = 600,
  height   = 400,
  renderer = gifski_renderer()
)

anim_save("figures/c4_case/map_foi_annual.gif", anim)
cat("Saved: figures/c4_case/map_foi_annual.gif\n")
##
# ══════════════════════════════════════════════════════════════════
# Underreporting factor visualization
# x축: municipality (North → Northeast → Central-West → Southeast → South)
# 케이스: reported cases / true infections (from true_inf)
# 호스프: rho_hosp posterior
# ══════════════════════════════════════════════════════════════════

library(tidyverse)
library(scales)

region_order <- c("North", "Northeast", "Central-West", "Southeast", "South")

region_colors <- c(
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
)

uf_map <- tibble(
  uf_code = c(11,12,13,14,15,16,17,
              21,22,23,24,25,26,27,28,29,
              31,32,33,35,
              41,42,43,
              50,51,52,53),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF")
)

region_map <- tibble(
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF"),
  region = c(rep("North",        7),
             rep("Northeast",    9),
             rep("Southeast",    4),
             rep("South",        3),
             rep("Central-West", 4))
)

# ── 케이스 underreporting: reported / true infections ─────────────
case_uf <- map_dfr(results_merged, function(res) {
  mc <- res$cases_obs$co_municipio[1]
  
  total_obs      <- sum(res$cases_obs$obs_cases)
  total_true_mean <- sum(res$true_inf$mean)
  total_true_q5   <- sum(res$true_inf$q5)
  total_true_q95  <- sum(res$true_inf$q95)
  
  tibble(
    co_municipio = mc,
    uf_mean      = total_obs / total_true_mean,
    uf_lo        = total_obs / total_true_q95,  # true 높으면 uf 낮음
    uf_hi        = total_obs / total_true_q5
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, desc(uf_mean)) %>%
  mutate(x_order = row_number())

case_uf <- case_uf %>%
  mutate(
    uf_hi = pmin(uf_hi, 1),
    uf_mean = pmin(uf_mean, 1)
  )

# ── hosp underreporting: rho_hosp posterior ───────────────────────
hosp_uf <- map_dfr(results_merged, function(res) {
  mc <- res$rho_hosp$co_municipio[1]
  tibble(
    co_municipio = mc,
    uf_mean      = res$rho_hosp$mean,
    uf_lo        = res$rho_hosp$q5,
    uf_hi        = res$rho_hosp$q95
  )
}) %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, desc(uf_mean)) %>%
  mutate(x_order = row_number())

# ── 지역 구분선 + 라벨 생성 함수 ──────────────────────────────────
make_region_annot <- function(df) {
  df %>%
    group_by(region) %>%
    summarise(x_mid = mean(x_order),
              x_end = max(x_order),
              .groups = "drop")
}

# ── 케이스 underreporting strip plot ──────────────────────────────
region_annot_case <- make_region_annot(case_uf)

p_uf_case <- ggplot(case_uf, aes(x = x_order)) +
  geom_linerange(
    aes(ymin = uf_lo, ymax = uf_hi, color = region),
    alpha = 0.3, linewidth = 0.4
  ) +
  geom_point(
    aes(y = uf_mean, color = region),
    size = 0.6, alpha = 0.8
  ) +
  geom_vline(
    data = region_annot_case %>%
      filter(x_end < max(case_uf$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  geom_text(
    data = region_annot_case,
    aes(x = x_mid, y = Inf, label = region, color = region),
    size = 3, fontface = "bold", vjust = 1.5
  ) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_x_continuous(breaks = NULL) +
  labs(
    # title    = "Case underreporting factor — reported cases / true infections",
    # subtitle = "Dot: mean | Range: 90% CI | Sorted by region then underreporting factor",
    x        = paste0("Municipality (n = ", nrow(case_uf), ")"),
    y        = "[Reported cases] / [True infections]"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

print(p_uf_case)
ggsave("figures/c4_case/uf_case_strip.png", p_uf_case,
       width = 12, height = 4, dpi = 500)

# ── hosp underreporting strip plot ────────────────────────────────
region_annot_hosp <- make_region_annot(hosp_uf)

p_uf_hosp <- ggplot(hosp_uf, aes(x = x_order)) +
  geom_linerange(
    aes(ymin = uf_lo, ymax = uf_hi, color = region),
    alpha = 0.3, linewidth = 0.4
  ) +
  geom_point(
    aes(y = uf_mean, color = region),
    size = 0.6, alpha = 0.8
  ) +
  geom_vline(
    data = region_annot_hosp %>%
      filter(x_end < max(hosp_uf$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  geom_text(
    data = region_annot_hosp,
    aes(x = x_mid, y = Inf, label = region, color = region),
    size = 3, fontface = "bold", vjust = 1.5
  ) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(0, NA)
  ) +
  scale_x_continuous(breaks = NULL) +
  labs(
    # title    = "Hospitalization underreporting factor (rho_hosp)",
    # subtitle = "Dot: posterior mean | Range: 90% CI | Sorted by region then underreporting factor",
    x        = paste0("Municipality (n = ", nrow(hosp_uf), ")"),
    y        = "Hospitalization UF"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

print(p_uf_hosp)
ggsave("figures/c4_case/uf_hosp_strip.png", p_uf_hosp,
       width = 12, height = 4, dpi = 500)
#####
#####
# ── prior 평균 붙이기 ──────────────────────────────────────────────
prior_case <- prior_tbl %>%
  select(co_municipio, prior_mean = prior_rho_mean)

prior_hosp <- prior_tbl %>%
  select(co_municipio, prior_mean = prior_rho_hosp_mean)

# ── 지역 매핑 ──────────────────────────────────────────────────────
uf_map <- tibble(
  uf_code = c(11,12,13,14,15,16,17,
              21,22,23,24,25,26,27,28,29,
              31,32,33,35,
              41,42,43,
              50,51,52,53),
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF")
)

region_map <- tibble(
  abbrev_state = c("RO","AC","AM","RR","PA","AP","TO",
                   "MA","PI","CE","RN","PB","PE","AL","SE","BA",
                   "MG","ES","RJ","SP",
                   "PR","SC","RS",
                   "MS","MT","GO","DF"),
  region = c(rep("North",        7),
             rep("Northeast",    9),
             rep("Southeast",    4),
             rep("South",        3),
             rep("Central-West", 4))
)

region_colors <- c(
  "North"        = "#2166AC",
  "Northeast"    = "#E31A1C",
  "Central-West" = "#33A02C",
  "Southeast"    = "#FF7F00",
  "South"        = "#8B4513"
)

region_order <- c("North", "Northeast", "Central-West", "Southeast", "South")

make_region_annot <- function(df) {
  df %>%
    group_by(region) %>%
    summarise(x_mid = mean(x_order),
              x_end = max(x_order),
              .groups = "drop")
}

# ── 케이스 rho posterior ───────────────────────────────────────────
case_uf <- map_dfr(results_merged, function(res) {
  mc <- res$rho$co_municipio[1]
  tibble(
    co_municipio = mc,
    uf_mean      = mean(res$rho$mean),
    uf_lo        = mean(res$rho$q5),
    uf_hi        = mean(res$rho$q95)
  )
}) %>%
  left_join(prior_case, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, desc(uf_mean)) %>%
  mutate(x_order = row_number())

# ── hosp rho_hosp posterior ───────────────────────────────────────
hosp_uf <- map_dfr(results_merged, function(res) {
  mc <- res$rho_hosp$co_municipio[1]
  tibble(
    co_municipio = mc,
    uf_mean      = res$rho_hosp$mean,
    uf_lo        = res$rho_hosp$q5,
    uf_hi        = res$rho_hosp$q95
  )
}) %>%
  left_join(prior_hosp, by = "co_municipio") %>%
  mutate(uf_code = as.integer(co_municipio %/% 10000L)) %>%
  left_join(uf_map,     by = "uf_code") %>%
  left_join(region_map, by = "abbrev_state") %>%
  mutate(region = factor(region, levels = region_order)) %>%
  filter(!is.na(region)) %>%
  arrange(region, desc(uf_mean)) %>%
  mutate(x_order = row_number())

# ── 케이스 strip plot ─────────────────────────────────────────────
region_annot_case <- make_region_annot(case_uf)

p_uf_case <- ggplot(case_uf, aes(x = x_order)) +
  geom_linerange(
    aes(ymin = uf_lo, ymax = uf_hi, color = region),
    alpha = 0.3, linewidth = 0.4
  ) +
  geom_point(
    aes(y = uf_mean, color = region),
    size = 0.6, alpha = 0.8
  ) +
  # prior 마커 — 맨 앞 레이어
  geom_point(
    aes(y = prior_mean),
    color = "grey50", size = 0.1, alpha = 0.4
  ) +
  geom_vline(
    data = region_annot_case %>%
      filter(x_end < max(case_uf$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  geom_text(
    data = region_annot_case,
    aes(x = x_mid, y = Inf, label = region, color = region),
    size = 3, fontface = "bold", vjust = 1.5
  ) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, NA)
  ) +
  scale_x_continuous(breaks = NULL) +
  labs(
    # title    = "Case underreporting factor (rho)",
    # subtitle = "Colored dot + range: posterior mean & 90% CI | Grey dot: prior mean",
    x        = paste0("Municipality (n = ", nrow(case_uf), ")"),
    y        = "Case underreporting factor"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

# print(p_uf_case)
ggsave("figures/c4_case/uf_case_strip.png", p_uf_case,
       width = 12, height = 3, dpi = 500)

# ── hosp strip plot ───────────────────────────────────────────────
region_annot_hosp <- make_region_annot(hosp_uf)

p_uf_hosp <- ggplot(hosp_uf, aes(x = x_order)) +
  geom_linerange(
    aes(ymin = uf_lo, ymax = uf_hi, color = region),
    alpha = 0.3, linewidth = 0.4
  ) +
  geom_point(
    aes(y = uf_mean, color = region),
    size = 0.6, alpha = 0.8
  ) +
  # prior 마커 — 맨 앞 레이어
  geom_point(
    aes(y = prior_mean),
    color = "grey50", size = 0.1, alpha = 0.4
  ) +
  geom_vline(
    data = region_annot_hosp %>%
      filter(x_end < max(hosp_uf$x_order)),
    aes(xintercept = x_end + 0.5),
    color = "grey60", linewidth = 0.4, linetype = "dashed"
  ) +
  geom_text(
    data = region_annot_hosp,
    aes(x = x_mid, y = Inf, label = region, color = region),
    size = 3, fontface = "bold", vjust = 1.5
  ) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(0, 0.075)
  ) +
  scale_x_continuous(breaks = NULL) +
  labs(
    # title    = "Hospitalization underreporting factor (rho_hosp)",
    # subtitle = "Colored dot + range: posterior mean & 90% CI | Grey dot: prior mean",
    x        = paste0("Municipality (n = ", nrow(hosp_uf), ")"),
    y        = "Hospitalization UF"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.subtitle      = element_text(size = 9, color = "grey40")
  )

# print(p_uf_hosp)
ggsave("figures/c4_case/uf_hosp_strip.png", p_uf_hosp,
       width = 12, height = 3, dpi = 500)

##
# ── 20개 municipality 샘플링 (지역별 균등하게) ────────────────────
set.seed(42)

sample_munis <- case_uf %>%
  group_by(region) %>%
  slice_sample(n = 4) %>%   # 5개 지역 × 4개 = 20개
  ungroup() %>%
  select(co_municipio, region, abbrev_state)

# ── FOI 시계열 추출 ────────────────────────────────────────────────
foi_sample <- map_dfr(sample_munis$co_municipio, function(mc) {
  res <- results_merged[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  res$lambda %>%
    select(year, foi_mean = mean, foi_q5 = q5, foi_q95 = q95) %>%
    mutate(co_municipio = mc)
}) %>%
  left_join(sample_munis, by = "co_municipio") %>%
  mutate(
    region       = factor(region, levels = region_order),
    muni_label   = paste0(co_municipio, "\n(", abbrev_state, ")")
  )

# ── 플롯 ──────────────────────────────────────────────────────────
p_foi_ts <- ggplot(foi_sample,
                   aes(x = year, y = foi_mean,
                       ymin = foi_q5, ymax = foi_q95,
                       color = region, fill = region)) +
  geom_ribbon(alpha = 0.2, color = NA) +
  geom_line(linewidth = 0.7) +
  scale_color_manual(values = region_colors, guide = "none") +
  scale_fill_manual( values = region_colors, guide = "none") +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2025)) +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(0, NA)
  ) +
  facet_wrap(~ muni_label, ncol = 5, scales = "free_y") +
  labs(
    title    = "Force of infection (FOI) time series — 20 sampled municipalities",
    subtitle = "Line: posterior mean | Ribbon: 90% CI | 4 per region",
    x        = NULL,
    y        = "FOI"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 7),
    panel.grid.minor = element_blank(),
    plot.subtitle    = element_text(size = 9, color = "grey40")
  )

print(p_foi_ts)
ggsave("figures/c4_case/foi_ts_sample.png", p_foi_ts,
       width = 14, height = 8, dpi = 500)


library(tidyverse)
library(scales)
library(forecast)   # ARIMA
library(splines)    # spline

pred_years <- 2025:2035
all_years  <- c(years, pred_years)

# ── 모델별 예측 함수 ───────────────────────────────────────────────

fit_linear <- function(foi_ts) {
  df  <- tibble(t = seq_along(foi_ts), foi = foi_ts)
  fit <- lm(foi ~ t, data = df)
  t_pred <- seq(length(foi_ts) + 1, length(foi_ts) + length(pred_years))
  pred   <- predict(fit, newdata = tibble(t = t_pred), interval = "prediction")
  tibble(
    year     = pred_years,
    foi_mean = pmax(pred[, "fit"], 0),
    foi_lo   = pmax(pred[, "lwr"], 0),
    foi_hi   = pmax(pred[, "upr"], 0),
    model    = "Linear trend"
  )
}

fit_arima <- function(foi_ts) {
  fit  <- auto.arima(foi_ts)
  pred <- forecast(fit, h = length(pred_years), level = 90)
  tibble(
    year     = pred_years,
    foi_mean = pmax(as.numeric(pred$mean),  0),
    foi_lo   = pmax(as.numeric(pred$lower), 0),
    foi_hi   = pmax(as.numeric(pred$upper), 0),
    model    = "ARIMA"
  )
}

fit_spline <- function(foi_ts, obs_years) {
  df  <- tibble(year = obs_years, foi = foi_ts)
  fit <- lm(foi ~ ns(year, df = 4), data = df)
  # 예측: 관측 기간 추세를 외삽
  newdf <- tibble(year = pred_years)
  pred  <- predict(fit, newdata = newdf, interval = "prediction")
  tibble(
    year     = pred_years,
    foi_mean = pmax(pred[, "fit"], 0),
    foi_lo   = pmax(pred[, "lwr"], 0),
    foi_hi   = pmax(pred[, "upr"], 0),
    model    = "Spline"
  )
}

# ── 샘플링된 20개 지역에 세 모델 적용 ─────────────────────────────
obs_years <- years  # 2015:2025

foi_pred_all <- map_dfr(sample_munis$co_municipio, function(mc) {
  res <- results_merged[[as.character(mc)]]
  if (is.null(res)) return(NULL)
  
  foi_ts <- res$lambda %>%
    arrange(year) %>%
    pull(mean)
  
  # 관측값
  obs <- res$lambda %>%
    arrange(year) %>%
    transmute(
      year     = year,
      foi_mean = mean,
      foi_lo   = q5,
      foi_hi   = q95,
      model    = "Observed"
    )
  
  # 세 모델 예측
  preds <- tryCatch(
    bind_rows(
      fit_linear(foi_ts),
      fit_arima( foi_ts),
      fit_spline(foi_ts, obs_years)
    ),
    error = function(e) {
      cat("Error for", mc, ":", e$message, "\n")
      NULL
    }
  )
  
  if (is.null(preds)) return(obs %>% mutate(co_municipio = mc))
  
  bind_rows(obs, preds) %>%
    mutate(co_municipio = mc)
}) %>%
  left_join(sample_munis, by = "co_municipio") %>%
  mutate(
    region     = factor(region, levels = region_order),
    muni_label = paste0(co_municipio, "\n(", abbrev_state, ")"),
    model      = factor(model, levels = c("Observed", "Linear trend",
                                          "ARIMA", "Spline"))
  )

# ── 색상 ───────────────────────────────────────────────────────────
model_colors <- c(
  "Observed"     = "black",
  "Linear trend" = "#E31A1C",
  "ARIMA"        = "#1F78B4",
  "Spline"       = "#33A02C"
)

# ── 플롯 ──────────────────────────────────────────────────────────
p_foi_pred <- ggplot(foi_pred_all,
                     aes(x = year, color = model, fill = model)) +
  # 예측 구간 음영
  geom_ribbon(
    data = foi_pred_all %>% filter(model != "Observed"),
    aes(ymin = foi_lo, ymax = foi_hi),
    alpha = 0.15, color = NA
  ) +
  # 관측 CI
  geom_ribbon(
    data = foi_pred_all %>% filter(model == "Observed"),
    aes(ymin = foi_lo, ymax = foi_hi),
    alpha = 0.2, color = NA
  ) +
  # 모든 모델 선
  geom_line(aes(y = foi_mean), linewidth = 0.7) +
  # 관측/예측 경계선
  geom_vline(
    xintercept = max(years) + 0.5,
    color = "grey50", linewidth = 0.4, linetype = "dotted"
  ) +
  scale_color_manual(values = model_colors, name = NULL) +
  scale_fill_manual( values = model_colors, name = NULL) +
  scale_x_continuous(breaks = c(2015, 2018, 2021, 2024, 2027, 2030)) +
  scale_y_continuous(
    labels = percent_format(accuracy = 0.1),
    limits = c(0, NA)
  ) +
  facet_wrap(~ muni_label, ncol = 5, scales = "free_y") +
  labs(
    title    = "FOI forecast — Linear trend vs ARIMA vs Spline",
    subtitle = "Black: observed (2015–2025) | Colored: forecast (2025–2030) | Dotted: forecast start",
    x        = NULL,
    y        = "FOI"
  ) +
  theme_bw(base_size = 9) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold", size = 7),
    panel.grid.minor = element_blank(),
    plot.subtitle    = element_text(size = 9, color = "grey40"),
    legend.position  = "bottom"
  )

print(p_foi_pred)
ggsave("figures/c4_case/foi_forecast_sample.png", p_foi_pred,
       width = 14, height = 8, dpi = 500)

##
library(sf)
library(viridis)
library(scales)

# ── 모든 municipality에 linear trend 피팅 ─────────────────────────
linear_trend_all <- map_dfr(names(results_merged), function(mc_chr) {
  mc  <- as.integer(mc_chr)
  res <- results_merged[[mc_chr]]
  if (is.null(res)) return(NULL)
  
  foi_ts <- res$lambda %>%
    arrange(year) %>%
    pull(mean)
  
  if (length(foi_ts) < 3) return(NULL)
  
  df  <- tibble(t = seq_along(foi_ts), foi = foi_ts)
  fit <- lm(foi ~ t, data = df)
  
  tibble(
    co_municipio = mc,
    slope        = coef(fit)["t"],        # 연간 FOI 변화량
    intercept    = coef(fit)[["(Intercept)"]],
    r_squared    = summary(fit)$r.squared
  )
})

cat("Linear trend fitted:", nrow(linear_trend_all), "municipalities\n")
cat("Slope range:", round(range(linear_trend_all$slope), 5), "\n")

# ── 지도 join ──────────────────────────────────────────────────────
muni_geo <- readRDS("data/geo/muni_geo_2020.rds") %>%
  mutate(co_municipio = as.integer(code_muni) %/% 10L)

map_slope <- muni_geo %>%
  left_join(linear_trend_all, by = "co_municipio")

# ── 대칭 스케일 (0 기준 발산형 팔레트) ────────────────────────────
slope_max <- max(abs(linear_trend_all$slope), na.rm = TRUE)

theme_map <- theme_void(base_size = 11) +
  theme(
    legend.position    = "right",
    legend.key.width   = unit(0.4, "cm"),
    legend.key.height  = unit(1.5, "cm"),
    legend.box.spacing = unit(0.0, "cm"),
    plot.title         = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.subtitle      = element_text(size = 9, color = "grey40", hjust = 0.5)
  )

p_map_slope <- ggplot(map_slope) +
  geom_sf(aes(fill = slope), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_distiller(
    palette  = "RdBu",
    limits   = c(-slope_max, slope_max),
    name     = "FOI trend\n(per year)",
    labels   = function(x) sprintf("%+.4f", x),
    na.value = "grey85"
  ) +
  labs(
    title    = "Linear trend in FOI — 2015 to 2025",
    subtitle = "Blue: declining FOI | Red: increasing FOI | Grey: not fitted"
  ) +
  theme_map

print(p_map_slope)
ggsave("figures/c4_case/map_foi_slope.png", p_map_slope,
       width = 6, height = 4, dpi = 500)

# ── 참고: R² 지도 (트랜드가 얼마나 선형인지) ──────────────────────
p_map_r2 <- ggplot(map_slope) +
  geom_sf(aes(fill = r_squared), color = NA) +
  coord_sf(xlim = c(-75, -36)) +
  scale_fill_viridis_c(
    option   = "mako",
    name     = "R²",
    limits   = c(0, 1),
    labels   = number_format(accuracy = 0.01),
    na.value = "grey85"
  ) +
  labs(
    title    = "Linear fit quality (R²) — FOI 2015–2025",
    subtitle = "High R²: FOI follows linear trend | Low R²: non-linear pattern"
  ) +
  theme_map

print(p_map_r2)
ggsave("figures/c4_case/map_foi_r2.png", p_map_r2,
       width = 6, height = 4, dpi = 500)