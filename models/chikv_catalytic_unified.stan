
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

