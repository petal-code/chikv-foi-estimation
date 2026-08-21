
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

