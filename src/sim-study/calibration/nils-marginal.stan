// Exact marginal version of the existing Gaussian / inverse-gamma NIL model.
// Used by the calibration example; no change to the production M5 backend.
functions {
  real nil_loss(real residual, vector k, real c) {
    real kr = k[residual < 0 ? 1 : 2] * residual;
    real u = square(kr);
    real a = sqrt(u + c) - sqrt(c);
    if (u <= c) a = u / (sqrt(u + c) + sqrt(c));
    return -expm1(-a);
  }
}
data {
  int<lower=1> n;
  int<lower=3> P;
  matrix[n,P] X;
  vector[n] y;
  vector<lower=0>[2] k;
  real<lower=0> c;
  real<lower=0> w;
  int<lower=2> n_tau;
  int<lower=2> n_ig;
  array[P-1] int<lower=1,upper=n_tau> tau_idx;
  vector<lower=0>[n_ig] a_tau;
  vector<lower=0>[n_ig] b_tau;
  int<lower=0> s;
  real intercept_mean;
  real<lower=0> intercept_sd;
}
transformed data {
  if (s != 0 || n_tau != n_ig)
    reject("This marginal calibration backend supports IG blocks without a spatial SDP block.");
  if (c <= 0 || w <= 0 || intercept_sd <= 0 || min(a_tau) <= 0 || min(b_tau) <= 0)
    reject("Loss and prior scales must be positive.");
}
parameters {
  vector[P] beta;
}
model {
  vector[n] residual = y-X*beta;
  beta[1] ~ normal(intercept_mean,intercept_sd);
  for (j in 1:n_ig) {
    int dimension = 0;
    real sum_squares = 0;
    for (l in 1:(P-1)) if (tau_idx[l] == j) {
      dimension += 1;
      sum_squares += square(beta[l+1]);
    }
    // Integrate N_d(0,v I) * IG(a,b) over v. Constants independent of beta
    // are omitted; the common block scale is NOT replaced by independent t's.
    target += -(a_tau[j]+0.5*dimension)*log(b_tau[j]+0.5*sum_squares);
  }
  for (i in 1:n) target += -w*nil_loss(residual[i],k,c);
}
generated quantities {
  vector<lower=0>[n_tau] tau2;
  vector<lower=0>[n_tau] tau;
  real total_loss = 0;
  real log_loss_kernel;
  for (j in 1:n_ig) {
    int dimension = 0;
    real sum_squares = 0;
    for (l in 1:(P-1)) if (tau_idx[l] == j) {
      dimension += 1;
      sum_squares += square(beta[l+1]);
    }
    tau2[j] = inv_gamma_rng(a_tau[j]+0.5*dimension,b_tau[j]+0.5*sum_squares);
    tau[j] = sqrt(tau2[j]);
  }
  for (i in 1:n) total_loss += nil_loss(y[i]-X[i]*beta,k,c);
  log_loss_kernel = -w*total_loss;
}
