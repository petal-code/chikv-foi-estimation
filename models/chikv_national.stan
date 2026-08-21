
data {
  int<lower=1> T;
  int<lower=1> A_age;

  array[T] int<lower=0, upper=1> hosp_valid;
  array[T] int<lower=0, upper=1> death_valid;

  array[A_age, T] int<lower=0> cases;
  array[A_age, T] int<lower=0> hosp;
  array[A_age, T] int<lower=0> deaths;

  vector<lower=0, upper=1>[A_age] q;
  vector<lower=0, upper=1>[A_age] h;
  vector<lower=0, upper=1>[A_age] d;

  vector<lower=0>[A_age] N_init;

  real prior_rho_mu;
  real prior_rho_hosp_mu;
  real prior_rho_death_mu;

  real<lower=0> sigma_case;
  real<lower=0> sigma_hosp;
  real<lower=0> sigma_death;

  real<lower=0> w_hosp;
  real<lower=0> w_death;
}

parameters {
  array[T] real<lower=0, upper=1> lambda;
  array[T] real<lower=0, upper=1> rho;
  real<lower=0, upper=1>          rho_hosp;
  real<lower=0, upper=1>          rho_death;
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
  array[A_age, T] real<lower=0> mu_death;
  for (a in 1:A_age)
    for (t in 1:T) {
      mu_cases[a, t] = fmax(
        (rho[t] * q[a] + rho_hosp * h[a] + rho_death * d[a]) * lambda[t] * S[a, t],
        1e-10
      );
      mu_hosp[a, t] = fmax(
        rho_hosp * h[a] * lambda[t] * S[a, t],
        1e-10
      );
      mu_death[a, t] = fmax(
        rho_death * d[a] * lambda[t] * S[a, t],
        1e-10
      );
    }
}

model {
  for (t in 1:T)
    lambda[t] ~ exponential(10) T[0, 1];

  for (t in 1:T)
    rho[t] ~ lognormal(prior_rho_mu, sigma_case) T[0, 1];

  rho_hosp ~ lognormal(prior_rho_hosp_mu, sigma_hosp) T[0, 1];

  rho_death ~ lognormal(prior_rho_death_mu, sigma_death) T[0, 1];

  for (a in 1:A_age)
    for (t in 1:T)
      target += poisson_lpmf(cases[a, t] | mu_cases[a, t]);

  for (a in 1:A_age)
    for (t in 1:T)
      if (hosp_valid[t])
        target += w_hosp * poisson_lpmf(hosp[a, t] | mu_hosp[a, t]);

  for (a in 1:A_age)
    for (t in 1:T)
      if (death_valid[t])
        target += w_death * poisson_lpmf(deaths[a, t] | mu_death[a, t]);
}

generated quantities {
  array[A_age, T] int cases_pred;
  array[A_age, T] int hosp_pred;
  array[A_age, T] int death_pred;
  for (a in 1:A_age)
    for (t in 1:T) {
      cases_pred[a, t] = poisson_rng(mu_cases[a, t]);
      hosp_pred[a, t]  = poisson_rng(mu_hosp[a, t]);
      death_pred[a, t] = poisson_rng(mu_death[a, t]);
    }

  array[T] real<lower=0> true_infections;
  for (t in 1:T) {
    true_infections[t] = 0.0;
    for (a in 1:A_age)
      true_infections[t] += lambda[t] * S[a, t];
  }
}

