
data {
  // -- Dimensions ------------------------------------------------
  int<lower=1> R;          // all municipalities (unified, for Sero-B)
  int<lower=1> R_cohort;   // cohort municipalities (Sero-A + case + hosp)
  int<lower=1> T;
  int<lower=1> A_age;
  int          year_start;

  // -- Cohort municipality index in unified (for lambda lookup) --
  array[R_cohort] int<lower=1, upper=R> cohort_r_idx;

  // -- Sero-A: blood donor, binned into A_age groups [rc, a, s] --
  int<lower=1> T_survey;
  array[T_survey]                int<lower=1, upper=T> survey_year_idx;
  array[R_cohort, A_age, T_survey] int<lower=0>        pos_sero_A;
  array[R_cohort, A_age, T_survey] int<lower=0>        tested_sero_A;

  // -- Sero-B: literature age-band [N_ref] -----------------------
  int<lower=0> N_ref;
  array[N_ref] int<lower=1, upper=R>  r_ref;
  array[N_ref] int<lower=0>           age_lo_ref;
  array[N_ref] int<lower=0>           age_hi_ref;
  array[N_ref] int<lower=1, upper=T>  survey_yr_ref_idx;
  array[N_ref] int<lower=0>           pos_ref;
  array[N_ref] int<lower=0>           tested_ref;

  // -- Case and hosp [rc, a, t] ----------------------------------
  array[R_cohort, A_age, T] int<lower=0> cases;
  array[R_cohort, A_age, T] int<lower=0> hosp;
  array[T] int<lower=0, upper=1>         hosp_valid;

  // -- Fixed age multipliers (max-normalized) --------------------
  vector<lower=0, upper=1>[A_age] q;
  vector<lower=0, upper=1>[A_age] h;

  // -- Initial population ----------------------------------------
  matrix<lower=0>[R_cohort, A_age] N_init_cohort;  // age-structured
  vector<lower=0>[R]               N_init_all;      // total per unified muni
}

parameters {
  // FOI: all municipalities x year
  array[R, T] real<lower=0, upper=1> lambda;

  // Case underreporting: cohort municipalities x year
  array[R_cohort, T] real<lower=0, upper=1> rho;
  vector<lower=0>[R_cohort] sigma_rho;

  // Hosp underreporting: cohort municipalities only
  vector<lower=0, upper=1>[R_cohort] rho_hosp;

  // NegBin overdispersion: cohort municipalities
  vector<lower=0>[R_cohort] phi_cases;
  vector<lower=0>[R_cohort] phi_hosp;
}

transformed parameters {
  // -- S[rc, a, t]: age-structured susceptibles (cohort only) ----
  array[R_cohort, A_age, T] real<lower=0> S;
  for (rc in 1:R_cohort) {
    int r = cohort_r_idx[rc];
    for (a in 1:A_age) {
      S[rc, a, 1] = N_init_cohort[rc, a];
      for (t in 2:T)
        S[rc, a, t] = fmax(S[rc, a, t-1] * exp(-lambda[r, t-1]), 1.0);
    }
  }

  // -- pi_sero_A: 1 - S/N_init [rc, a, t] -----------------------
  array[R_cohort, A_age, T] real<lower=0, upper=1> pi_sero_A;
  for (rc in 1:R_cohort)
    for (a in 1:A_age)
      for (t in 1:T)
        pi_sero_A[rc, a, t] = 1.0 - S[rc, a, t] / N_init_cohort[rc, a];

  // -- pi_sero_B: age-band averaged cumulative FOI [N_ref] -------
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

  // -- mu_cases, mu_hosp [rc, a, t] ------------------------------
  array[R_cohort, A_age, T] real<lower=0> mu_cases;
  array[R_cohort, A_age, T] real<lower=0> mu_hosp;
  for (rc in 1:R_cohort) {
    int r = cohort_r_idx[rc];
    for (a in 1:A_age)
      for (t in 1:T) {
        mu_cases[rc, a, t] = fmax(
          rho[rc, t] * q[a] * lambda[r, t] * S[rc, a, t],
          1e-10
        );
        mu_hosp[rc, a, t] = fmax(
          rho_hosp[rc] * h[a] * lambda[r, t] * S[rc, a, t],
          1e-10
        );
      }
  }
}

model {
  // -- Priors ----------------------------------------------------
  sigma_rho ~ normal(0, 1);
  phi_cases ~ normal(0, 10);
  phi_hosp  ~ normal(0, 10);

  // -- Rho random walk (cohort municipalities) -------------------
  for (rc in 1:R_cohort)
    for (t in 2:T)
      rho[rc, t] ~ normal(rho[rc, t-1], sigma_rho[rc]);

  // -- Sero-A likelihood (binomial) ------------------------------
  for (rc in 1:R_cohort)
    for (s in 1:T_survey)
      for (a in 1:A_age)
        if (tested_sero_A[rc, a, s] > 0)
          pos_sero_A[rc, a, s] ~ binomial(
            tested_sero_A[rc, a, s],
            pi_sero_A[rc, a, survey_year_idx[s]]
          );

  // -- Sero-B likelihood (binomial) ------------------------------
  for (i in 1:N_ref)
    if (tested_ref[i] > 0)
      pos_ref[i] ~ binomial(tested_ref[i], pi_ref[i]);

  // -- Case likelihood (NegBin) ----------------------------------
  for (rc in 1:R_cohort)
    for (a in 1:A_age)
      for (t in 1:T)
        cases[rc, a, t] ~ neg_binomial_2(mu_cases[rc, a, t], phi_cases[rc]);

  // -- Hosp likelihood (NegBin, valid years only) ----------------
  for (rc in 1:R_cohort)
    for (a in 1:A_age)
      for (t in 1:T)
        if (hosp_valid[t])
          hosp[rc, a, t] ~ neg_binomial_2(mu_hosp[rc, a, t], phi_hosp[rc]);
}

generated quantities {
  // -- Posterior predictive: cases and hosp ----------------------
  array[R_cohort, A_age, T] int cases_pred;
  array[R_cohort, A_age, T] int hosp_pred;
  for (rc in 1:R_cohort)
    for (a in 1:A_age)
      for (t in 1:T) {
        cases_pred[rc, a, t] = neg_binomial_2_rng(mu_cases[rc, a, t], phi_cases[rc]);
        hosp_pred[rc, a, t]  = neg_binomial_2_rng(mu_hosp[rc, a, t],  phi_hosp[rc]);
      }

  // -- Sero-A posterior predictive -------------------------------
  array[R_cohort, A_age, T_survey] int pos_sero_A_pred;
  for (rc in 1:R_cohort)
    for (s in 1:T_survey)
      for (a in 1:A_age)
        pos_sero_A_pred[rc, a, s] = (tested_sero_A[rc, a, s] > 0)
          ? binomial_rng(tested_sero_A[rc, a, s],
                         pi_sero_A[rc, a, survey_year_idx[s]])
          : 0;

  // -- Sero-B posterior predictive -------------------------------
  array[N_ref] int pos_ref_pred;
  for (i in 1:N_ref)
    pos_ref_pred[i] = (tested_ref[i] > 0)
      ? binomial_rng(tested_ref[i], pi_ref[i])
      : 0;

  // -- True infections [R, T] (all municipalities) ---------------
  array[R, T] real<lower=0> true_infections;
  for (r in 1:R)
    for (t in 1:T) {
      true_infections[r, t] = 0.0;
      for (a in 1:A_age)
        // approximate: use N_init_all / A_age as per-age population
        true_infections[r, t] += lambda[r, t] * (N_init_all[r] / A_age)
          * exp(-sum(lambda[r, 1:t]));
    }

  // -- Population-weighted seroprevalence (cohort, age-structured)
  array[R_cohort, T] real<lower=0, upper=1> pi_pop_full;
  for (rc in 1:R_cohort)
    for (t in 1:T) {
      real num = 0.0;
      real den = 0.0;
      for (a in 1:A_age) {
        num += pi_sero_A[rc, a, t] * N_init_cohort[rc, a];
        den += N_init_cohort[rc, a];
      }
      pi_pop_full[rc, t] = num / den;
    }
}

