# Stan data assembly for the national fit. Sourced after R/constants.R,
# which supplies years, T, A_age, age_labels, hosp_valid and death_valid;
# the per-municipality inputs df_national (cases), df_severe (hospitalisations
# and deaths) and pop_2015 are globals.

parse_idx2_nat <- function(df) {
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
  
  pop_j <- pop_2015 %>% filter(co_municipio == muni_code)
  N_init_j <- rep(0.0, A_age)
  for (k in seq_len(nrow(pop_j))) {
    a <- match(as.character(pop_j$age_grp[k]), age_labels)
    if (!is.na(a)) N_init_j[a] <- pop_j$pop[k]
  }
  N_init_j <- pmax(N_init_j, 1.0)
  
  prior_j <- prior_tbl %>% filter(co_municipio == muni_code)
  
  prior_rho_mu       <- log(prior_j$prior_rho_median)
  prior_rho_hosp_mu  <- log(prior_j$prior_rho_hosp_median)
  prior_rho_death_mu <- log(prior_j$prior_rho_death_median)
  
  list(
    T                  = T,
    A_age              = A_age,
    hosp_valid         = as.array(hosp_valid),
    death_valid        = as.array(death_valid),
    cases              = cases_arr_j,
    hosp               = hosp_arr_j,
    deaths             = death_arr_j,
    q                  = as.array(q_vec),
    h                  = as.array(h_vec),
    d                  = as.array(d_vec),
    N_init             = N_init_j,
    prior_rho_mu       = prior_rho_mu,
    prior_rho_hosp_mu  = prior_rho_hosp_mu,
    prior_rho_death_mu = prior_rho_death_mu,
    sigma_case         = sigma_case,
    sigma_hosp         = sigma_hosp,
    sigma_death        = sigma_death,
    w_hosp             = w_hosp_national,
    w_death            = w_death_national
  )
}
