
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

  real<lower=0> w_hosp;
  real<lower=0> w_death;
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
  // -- Priors ----------------------------------------------------
  phi_cases ~ normal(0, 10);
  phi_hosp  ~ normal(0, 10);

  // -- Case likelihood (NegBin, unweighted) -----------------------
  for (a in 1:A_age)
    for (t in 1:T)
      cases[a, t] ~ neg_binomial_2(mu_cases[a, t], phi_cases);

  // -- Hosp likelihood (NegBin, valid years only, weighted w_hosp) --
  for (a in 1:A_age)
    for (t in 1:T)
      if (hosp_valid[t])
        target += w_hosp * neg_binomial_2_lpmf(hosp[a, t] | mu_hosp[a, t], phi_hosp);

  // -- Death likelihood (Poisson, all years 2015+, weighted w_death) --
  for (a in 1:A_age)
    for (t in 1:T)
      if (death_valid[t])
        target += w_death * poisson_lpmf(deaths[a, t] | mu_death[a, t]);

  // -- Sero-A likelihood (binomial) ------------------------------
  if (has_sero_a) {
    for (s in 1:T_survey)
      for (a in 1:A_age)
        if (tested_sero_a[a, s] > 0)
          pos_sero_a[a, s] ~ binomial(
            tested_sero_a[a, s],
            pi_sero_a[a, survey_year_idx[s]]
          );
  }

  // -- Sero-B likelihood (binomial) ------------------------------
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

