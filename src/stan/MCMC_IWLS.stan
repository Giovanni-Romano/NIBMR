// Generalized-Bayes target of MCMC_IWLS in ../01b-mcmc.R.
// See README.md for the deliberate correction to the GMRF coefficient prior.
functions {
  real nil_loss(real residual, vector k, real c) {
    real kr = k[residual < 0 ? 1 : 2] * residual;
    // Equivalent to 1 - exp(sqrt(c) - sqrt(kr^2 + c)), g = 1.
    return -expm1(sqrt(c) - sqrt(square(kr) + c));
  }

  real response_mode(real eta, int link_id) {
    if (link_id == 2) return inv_logit(eta);
    return eta;
  }
}

data {
  int<lower=1> n;
  int<lower=1> P;
  matrix[n, P] X; // Includes the intercept column of ones.
  vector[n] y;
  vector<lower=0>[n] freq;
  vector<lower=0>[2] k; // Negative-residual side, positive-residual side.
  real<lower=0> c;
  real<lower=0> w; // Fixed externally, normally by the R CV helper.
  int<lower=1, upper=2> link_id; // 1: identity; 2: inverse logit.

  int<lower=0> n_tau;
  array[P - 1] int<lower=1, upper=n_tau> tau_idx;
  vector<lower=0>[n_tau] a_tau;
  vector<lower=0>[n_tau] b_tau;
  real intercept_mean;
  real<lower=0> intercept_sd;

  // Zero-dimensional objects disable the corresponding optional terms.
  int<lower=0, upper=1> use_re;
  int<lower=0> n_id;
  array[n] int<lower=0, upper=n_id> id;
  real<lower=0> theta_re;

  int<lower=0, upper=1> use_gmrf;
  int<lower=0, upper=P - 1> s_gmrf;
  matrix[s_gmrf, s_gmrf] K_GMRF;
  real<lower=0> theta_GMRF;
}

transformed data {
  int n_independent = P - 1 - s_gmrf;
  if (c <= 0 || w <= 0 || intercept_sd <= 0)
    reject("c, w and intercept_sd must be strictly positive.");
  if (sum(freq) <= 0) reject("freq must have positive total weight.");
  for (i in 1:n) {
    if (X[i, 1] != 1) reject("The first column of X must be ones.");
    if (use_re == 1 && id[i] == 0) reject("Active id must start at 1.");
  }
  if (use_re == 1 && (n_id == 0 || theta_re <= 0))
    reject("Random intercepts need n_id > 0 and theta_re > 0.");
  if (use_re == 0 && n_id != 0) reject("Set n_id = 0 without random effects.");
  if (use_gmrf == 0 && s_gmrf != 0) reject("Set s_gmrf = 0 without a GMRF.");
  if (use_gmrf == 1) {
    if (s_gmrf == 0 || n_tau == 0 || theta_GMRF <= 0)
      reject("A GMRF needs a nonempty spatial block and positive theta_GMRF.");
    // The current R sampler uses rank_K = s; retain its full-rank convention.
    // Cholesky also checks that the supplied precision is positive definite.
    {
      matrix[s_gmrf, s_gmrf] L_K = cholesky_decompose(K_GMRF);
    }
    for (j in (n_independent + 1):(P - 1)) {
      if (tau_idx[j] != n_tau) reject("GMRF coefficients must use the final tau.");
    }
  }
  if (n_independent > 0) {
    for (j in 1:n_independent) {
      if (use_gmrf == 1 && tau_idx[j] == n_tau)
        reject("Only GMRF coefficients may use the final GMRF tau.");
    }
  }
  if (n_tau > 0) {
    for (j in 1:n_tau) {
      if ((use_gmrf == 0 || j < n_tau) && (a_tau[j] <= 0 || b_tau[j] <= 0))
        reject("Inverse-gamma shapes and scales must be positive.");
    }
  }
}

parameters {
  vector[P] beta;
  vector<lower=0>[n_tau] tau2; // Variances, not standard deviations.
  vector[n_id] u;
  vector<lower=0>[use_re] sigma2u;
}

transformed parameters {
  vector<lower=0>[n_tau] tau = sqrt(tau2); // Same scale as R's tau output.
}

model {
  vector[n] eta = X * beta;
  beta[1] ~ normal(intercept_mean, intercept_sd);

  if (n_independent > 0) {
    for (j in 1:n_independent)
      beta[j + 1] ~ normal(0, tau[tau_idx[j]]);
  }
  if (n_tau > 0) {
    for (j in 1:n_tau) {
      if (use_gmrf == 1 && j == n_tau)
        tau2[j] ~ weibull(0.5, theta_GMRF);
      else
        tau2[j] ~ inv_gamma(a_tau[j], b_tau[j]);
    }
  }
  if (use_gmrf == 1) {
    // Deliberate correction: R uses I here, but K_GMRF in its variance update.
    tail(beta, s_gmrf) ~ multi_normal_prec(rep_vector(0, s_gmrf),
                                         K_GMRF / tau2[n_tau]);
  }
  if (use_re == 1) {
    sigma2u[1] ~ weibull(0.5, theta_re);
    u ~ normal(0, sqrt(sigma2u[1]));
    for (i in 1:n) eta[i] += u[id[i]];
  }

  // Loss-based update: no likelihood normalization or residual-scale parameter.
  for (i in 1:n)
    target += -w * freq[i] * nil_loss(y[i] - response_mode(eta[i], link_id), k, c);
}

generated quantities {
  real weighted_loss = 0;
  real log_loss_kernel;
  {
    vector[n] eta = X * beta;
    if (use_re == 1) {
      for (i in 1:n) eta[i] += u[id[i]];
    }
    for (i in 1:n)
      weighted_loss += freq[i] * nil_loss(y[i] - response_mode(eta[i], link_id), k, c);
  }
  log_loss_kernel = -w * weighted_loss;
}
