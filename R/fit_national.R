# One municipality, fitted and summarised on a cluster worker. Everything it
# reads is exported explicitly by the caller's clusterExport(): compiled
# CmdStanModel objects do not serialise, so mod_national is re-attached there.
#
# The return value carries the parameter draws alongside the summaries. The
# driver splits them apart before saving, so the summary file keeps the shape
# every downstream script expects.

# adapt_delta = NULL leaves CmdStan's own default in place, so the existing
# fit scripts are unchanged; the refit script raises it for municipalities
# whose chains did not mix. iter_sampling defaults to the value every fit
# script has always used, so exposing it changes nothing already run.
fit_single_parallel <- function(muni_code, n_cores = N_CORES_PER_FIT,
                                adapt_delta = NULL, iter_warmup = 500,
                                iter_sampling = 500) {
  cat("Fitting municipality:", muni_code, "\n")
  
  stan_data_j <- tryCatch(
    build_stan_data(muni_code),
    error = function(e) { cat("  Data error:", e$message, "\n"); NULL }
  )
  if (is.null(stan_data_j)) return(NULL)
  
  N_total <- sum(stan_data_j$N_init)
  cat("  Cases:", sum(stan_data_j$cases),
      "| Hosp:", sum(stan_data_j$hosp),
      "| Death:", sum(stan_data_j$deaths),
      "| w_hosp:", round(stan_data_j$w_hosp, 1),
      "| w_death:", round(stan_data_j$w_death, 1), "\n")
  
  fit_j <- tryCatch(
    mod_national$sample(
      data            = stan_data_j,
      seed            = 42,
      chains          = 4,
      parallel_chains = n_cores,
      iter_warmup     = iter_warmup,
      iter_sampling   = iter_sampling,
      adapt_delta     = adapt_delta,
      refresh         = 0,
      show_messages   = FALSE
    ),
    error = function(e) { cat("  Fit error:", e$message, "\n"); NULL }
  )
  if (is.null(fit_j)) return(NULL)
  
  lambda_s <- summarise_fit(fit_j, "lambda") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code)
  
  rho_s <- summarise_fit(fit_j, "rho") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code)
  
  rho_hosp_s <- summarise_fit(fit_j, "rho_hosp") %>%
    mutate(co_municipio = muni_code)
  
  rho_death_s <- summarise_fit(fit_j, "rho_death") %>%
    mutate(co_municipio = muni_code)
  
  true_inf_s <- summarise_fit(fit_j, "true_infections") %>%
    mutate(t = as.integer(str_extract(variable, "\\d+")),
           year = years[t], co_municipio = muni_code)
  
  cases_pred_s <- agg_pred_summary(fit_j, "cases_pred", A_age, T, years) %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  cases_obs_s <- apply(stan_data_j$cases, 2, sum) %>%
    tibble(year = years, obs_cases = .) %>%
    mutate(co_municipio = muni_code,
           incidence    = obs_cases / N_total * 1e5)
  
  hosp_pred_s <- agg_pred_summary(fit_j, "hosp_pred", A_age, T, years) %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  hosp_obs_s <- apply(stan_data_j$hosp, 2, sum) %>%
    tibble(year = years, obs_hosp = .) %>%
    filter(year >= 2017) %>%
    mutate(co_municipio = muni_code,
           hosp_inc     = obs_hosp / N_total * 1e5)
  
  death_pred_s <- agg_pred_summary(fit_j, "death_pred", A_age, T, years) %>%
    mutate(co_municipio = muni_code,
           across(starts_with("pred"), ~ .x / N_total * 1e5))
  
  death_obs_s <- apply(stan_data_j$deaths, 2, sum) %>%
    tibble(year = years, obs_death = .) %>%
    mutate(co_municipio = muni_code,
           death_inc    = obs_death / N_total * 1e5)
  
  list(
    lambda     = lambda_s,
    rho        = rho_s,
    rho_hosp   = rho_hosp_s,
    rho_death  = rho_death_s,
    true_inf   = true_inf_s,
    cases_pred = cases_pred_s,
    cases_obs  = cases_obs_s,
    hosp_pred  = hosp_pred_s,
    hosp_obs   = hosp_obs_s,
    death_pred = death_pred_s,
    death_obs  = death_obs_s,
    w_hosp     = stan_data_j$w_hosp,
    w_death    = stan_data_j$w_death,
    diag       = fit_j$diagnostic_summary(),
    draws      = extract_param_draws(fit_j)
  )
}
