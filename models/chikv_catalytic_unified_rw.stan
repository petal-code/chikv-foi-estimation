
data {

  // -- Dimensions --------------------------------------------------
  int<lower=1> R;          // total municipalities (23)
  int<lower=1> T;          // number of years (2014-2025 = 12)
  int          year_start; // first calendar year (2014)

  // -- Sero A: blood donor individual data (7 municipalities) ------
  int<lower=1> R_A;        // number of sero-A municipalities (7)
  int<lower=1> A_sero;     // number of 1-yr age groups
  int<lower=1> T_survey;   // number of survey time points (3)

  array[R_A]              int<lower=1, upper=R> sero_A_r_idx;
  array[T_survey]         int<lower=1, upper=T> survey_year_idx;
  array[A_sero]           int<lower=0>          ages_sero;
  array[R_A, A_sero, T_survey] int<lower=0>     pos_A;
  array[R_A, A_sero, T_survey] int<lower=0>     tested_A;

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

  // -- FOI: log-scale random walk ----------------------------------
  // lambda_log[r, 1]    : first-year log-FOI
  // lambda_log[r, 2:T]  : increments, so lambda_log[r,t] = sum of init + increments
  // Reparametrize as: lambda_log_raw[r, t] where
  //   t=1 -> actual log(lambda[r,1])
  //   t>1 -> innovation ~ normal(0, sigma[r])
  array[R, T] real lambda_log_raw;   // raw: first col = initial, rest = innovations
  // array[R, T] real<upper=1> lambda_log_raw;   // raw: first col = initial, rest = innovations
  vector<lower=0>[R] sigma;          // per-municipality random walk SD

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

  // -- Random walk prior -------------------------------------------
  // sigma[r]: half_normal(0, 1) — positive by constraint
  sigma ~ normal(0, 1);

  for (r in 1:R) {
    // First year: weakly informative prior on log scale
    // log(0.05) ≈ -3; SD=1 covers roughly [0.002, 0.4] on lambda scale
    // lambda_log_raw[r, 1] ~ normal(-3.0, 1.0);

    // Innovations: zero-mean normal with municipality-specific SD
    for (t in 2:T)
      lambda_log_raw[r, t] ~ normal(0.0, sigma[r]);
  }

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

  // -- Case likelihood: Poisson ------------------------------------
  for (r in 1:R)
    for (t in 1:T)
      cases[r, t] ~ poisson(mu_cases[r, t]);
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
  array[R, T] int cases_pred;

  for (r in 1:R)
    for (t in 1:T)
      cases_pred[r, t] = poisson_rng(mu_cases[r, t]);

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

