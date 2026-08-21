library(tidyverse)
library(readxl)

results <- readRDS("results/chikv_results.rds")
fitted_muni_codes <- as.integer(names(results))

case_uf_gs <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  tibble(co_municipio = mc, uf_median = mean(res$rho$median))
})

hosp_uf_gs <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  tibble(co_municipio = mc, uf_median = res$rho_hosp$median)
})

death_uf_gs <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  tibble(co_municipio = mc, uf_median = res$rho_death$median)
})

surveil_raw <- read_excel(
  "data/Median index of relative surveillance capacity by municipality.xlsx"
) %>%
  transmute(
    co_municipio   = as.integer(CD_MUN) %/% 10L,
    median_surveil = median_surveil
  )

# ══════════════════════════════════════════════════════════════════
# Leave-one-out: surveillance-based prediction error
# (mean_gs_uf and mean_gs_surveil recomputed WITHOUT the held-out
#  municipality each time, to avoid leakage)
# ══════════════════════════════════════════════════════════════════

loo_surveil_sigma <- function(uf_df, surveil_df) {
  df <- uf_df %>% left_join(surveil_df, by = "co_municipio")
  n  <- nrow(df)
  
  if (any(is.na(df$median_surveil))) {
    cat("  Warning:", sum(is.na(df$median_surveil)),
        "gold-standard municipalities missing surveillance index — dropped\n")
    df <- df %>% filter(!is.na(median_surveil))
    n  <- nrow(df)
  }
  
  log_errors <- map_dbl(seq_len(n), function(i) {
    train <- df[-i, ]
    test  <- df[i, ]
    
    mean_gs_uf      <- mean(train$uf_median)
    mean_gs_surveil <- mean(train$median_surveil)
    
    predicted_i <- mean_gs_uf * (test$median_surveil / mean_gs_surveil)
    observed_i  <- test$uf_median
    
    log(observed_i / predicted_i)
  })
  
  log_errors
}

cat("Case:\n")
loo_log_errors_case_surveil <- loo_surveil_sigma(case_uf_gs, surveil_raw)
print(round(loo_log_errors_case_surveil, 3))

cat("\nHosp:\n")
loo_log_errors_hosp_surveil <- loo_surveil_sigma(hosp_uf_gs, surveil_raw)
print(round(loo_log_errors_hosp_surveil, 3))

cat("\nDeath:\n")
loo_log_errors_death_surveil <- loo_surveil_sigma(death_uf_gs, surveil_raw)
print(round(loo_log_errors_death_surveil, 3))

sigma_case_between_surveil  <- sd(loo_log_errors_case_surveil)
sigma_hosp_between_surveil  <- sd(loo_log_errors_hosp_surveil)
sigma_death_between_surveil <- sd(loo_log_errors_death_surveil)

cat("\nBetween-municipality sigma (LOO, surveillance) — case:",
    round(sigma_case_between_surveil, 3),
    "| hosp:", round(sigma_hosp_between_surveil, 3),
    "| death:", round(sigma_death_between_surveil, 3), "\n\n")

# ══════════════════════════════════════════════════════════════════
# Within-municipality year-to-year variance (case only — same data
# property regardless of extrapolation method, recomputed here for
# standalone independence)
# ══════════════════════════════════════════════════════════════════

within_log_errors <- map_dfr(fitted_muni_codes, function(mc) {
  res <- results[[as.character(mc)]]
  rho_yearly <- res$rho$median
  muni_mean  <- mean(rho_yearly)
  
  tibble(
    co_municipio = mc,
    year         = res$rho$year,
    rho_t        = rho_yearly,
    muni_mean    = muni_mean,
    log_error    = log(rho_t / muni_mean)
  )
})

within_var_case <- var(within_log_errors$log_error)
cat("Within-municipality year-to-year variance (case):",
    round(within_var_case, 4), "\n\n")

# ══════════════════════════════════════════════════════════════════
# Final sigma
# ══════════════════════════════════════════════════════════════════

sigma_case_surveil  <- sqrt(sigma_case_between_surveil^2 + within_var_case)
sigma_hosp_surveil  <- sigma_hosp_between_surveil
sigma_death_surveil <- sigma_death_between_surveil

cat("Final sigma (surveillance-based) — case:", round(sigma_case_surveil, 3),
    "| hosp:", round(sigma_hosp_surveil, 3),
    "| death:", round(sigma_death_surveil, 3), "\n\n")

surveil_sigma_tbl <- tibble(
  outcome = c("case", "hosp", "death"),
  sigma   = c(sigma_case_surveil, sigma_hosp_surveil, sigma_death_surveil)
)

dir.create("results", showWarnings = FALSE)
saveRDS(surveil_sigma_tbl, "results/surveil_sigma.rds")
cat("Sigma table saved to results/surveil_sigma.rds\n")
print(surveil_sigma_tbl)