# Stan implementation of MCMC_IWLS

`MCMC_IWLS.stan` implements the generalized-Bayes model targeted by the current
`MCMC_IWLS` in `../01b-mcmc.R`, using Stan's sampler instead of IWLS proposals.
The optional GMRF coefficient prior is corrected as described below. Existing
source files are not changed. `prepare-data.R` is standalone and needs only base R.

## Model

The predictor is `eta = X beta + u[id]`, where `X` has columns in this order:
intercept, binary effects, continuous linear effects, nonlinear DR blocks in
covariate order, and spatial coefficients. The response mode is `eta` for the
identity link or `inv_logit(eta)` for the logit option. As in the R code, the
random intercept is added **before** applying the link.

The posterior kernel multiplies the priors below by

```
exp(-w * sum(freq[i] * loss(y[i] - mode[i])))
loss(r) = 1 - exp(sqrt(c) - sqrt((k_side * r)^2 + c))
k_side = k[1] if r < 0, otherwise k[2]
```

This is `loss_asymm` with its default `g = 1`; the loss at zero is zero. There is
no observation-density normalizing constant, residual variance, or generative
response distribution. The generated quantities are the weighted total loss
and its negative multiple `log_loss_kernel`; the latter is not a normalized
log likelihood for ordinary LOO/WAIC.

* `beta[1] ~ normal(intercept_mean, intercept_sd)`, with defaults 0 and 100.
* Each binary and linear coefficient has its own zero-mean Gaussian prior.
  Each nonlinear DR block and the whole `Z_spat` block share one scale per block.
* The corresponding variances `tau2[j] ~ inv_gamma(a_tau[j], b_tau[j])` produce
  the R full conditional with shape `a_tau[j] + block_size/2` and inverse-gamma
  scale `b_tau[j] + sum(beta_block^2)/2`. R calls the latter the gamma *rate*
  when drawing the reciprocal variance. `tau = sqrt(tau2)` matches R's output.
* Optional `u ~ normal(0, sqrt(sigma2u[1]))`, independently across groups, with
  `sigma2u[1] ~ weibull(0.5, theta_re)`. On the log-variance scale `z`, this
  gives exactly `(1-n_id)*z/2 - sum(u^2)/(2*exp(z)) - sqrt(exp(z)/theta_re)`,
  including the log-variance Jacobian used in `eval_logfullcond_SDP`.

Variances are Stan parameters. Stan handles their positivity transformations;
no extra manual log-variance Jacobian is added. Gaussian normalization terms
are retained because they depend on sampled variances.

## GMRF correction and rank convention

When `X_GMRF` is supplied, the spatial prior is
`beta_spatial ~ multi_normal_prec(0, K_GMRF / tau2_spatial)`, and
`tau2_spatial ~ weibull(0.5, theta_GMRF)`. This consistently uses `K_GMRF` in
both the coefficient and variance conditionals, as requested.

The current R sampler instead uses an identity coefficient penalty in
`eval_logfullcond_beta`, but `K_GMRF` in its spatial variance update. For
nonidentity `K_GMRF`, those conditionals are incompatible with one joint
posterior. The Stan model deliberately corrects the coefficient conditional;
it is exactly equivalent to that R path when `K_GMRF` is identity.

`K_GMRF` must be symmetric positive definite. The R variance update explicitly
sets `rank_K = s`, so this implementation retains the full-rank convention.
For an intrinsic, singular GMRF, first supply a constrained full-rank basis:
if `Q` spans the positive-eigenvalue subspace, pass `X_GMRF %*% Q` and
`t(Q) %*% K_GMRF %*% Q`. Choose and calibrate that constrained model explicitly;
it is not automatically substituted. In particular, recompute `theta_GMRF`
and the dimension-dependent calibration for the supplied basis.

## Usage

Run from the `R` project directory, with your existing design matrices and
hyperparameters:

```r
source("src/stan/prepare-data.R")
prepared <- prepare_mcmc_iwls_stan_data(
  y = y, X_dummy = X_dummy, X_cont = X_cont, Z_cont = Z_cont,
  Z_spat = Z_spat, d = d, id = id, freq = freq,
  k = k, c = c, a_tau = a_tau, b_tau = b_tau,
  theta_re = theta_re, link = "logit",
  intercept_mean = 0, intercept_sd = 100,
  beta0 = beta0, K_fold = 50, seed = 123
)

sm <- rstan::stan_model(file = "src/stan/MCMC_IWLS.stan", auto_write = FALSE)
fit <- rstan::sampling(sm, data = prepared$data, chains = 4,
                      iter = 2000, warmup = 1000, seed = 123)
print(fit, pars = c("beta", "tau", "sigma2u"))
rstan::check_hmc_diagnostics(fit)
```

Omit absent design matrices, `id`, and their hyperparameters. For a GMRF,
replace `Z_spat` with `X_GMRF`, `K_GMRF`, and `theta_GMRF`. For a model without
nonlinear terms, set `d = rep(0L, ncol(X_cont))`, or `integer(0)` when there are
no continuous covariates. `Z_cont` can be a concatenated matrix or a list of
one matrix per continuous covariate. DR bases and covariate scaling must be
the same ones used for the R model; the helper does not construct or rescale them.

`a_tau` and `b_tau` have length `q + p + p_nonlin + I(s > 0)`, including the
final spatial entry even for a GMRF, where that entry is unused and can be zero.
The intercept has no entry in these vectors. `freq` defaults to one and scalar
weights are replicated. Group indices follow `match(id, unique(id))`, matching R;
`prepared$id_levels` records the original labels.

To reuse a fitted sampler's calibration exactly, supply
`w = out_MCMC$calibration$w`. Otherwise the helper reproduces the sampler's
fold assignment, unpenalized `optim(method = "L-BFGS-B")` objective, and
`w = (P/2) / (sum(held_out_losses)/sum(freq))`. Random effects and variance
hyperparameters are excluded from `P` and from the CV predictor, just as in R.
`beta0` is required only for this optimization and does not set the intercept
prior or Stan initial values. As in R, a supplied CV seed sets R's RNG seed.

The helper supports identity and inverse-logit response mappings, which are
the mappings used by the repository. Other arbitrary R link functions need an
explicit Stan implementation in `response_mode` plus an extended `link_id`.
The proposal-only arguments `k_deriv`, `c_deriv`, `step`, and `hess_eps` do not
enter the target and are intentionally absent. Stan iteration and warmup
settings are supplied to its sampling API. Acceptance counters and the R
per-update `logpost` matrix have no direct Stan equivalents. `sigma2u` is a
length-one vector when active and a length-zero vector otherwise.

## Verification

Run `Rscript --vanilla src/stan/tests.R` from the `R` directory. This translates
and compiles the model in a temporary directory, checks optional-term layouts
and CV calibration against `MCMC_IWLS`, and compares Stan log-density changes
with the R full-conditionals and the corrected GMRF density. It does not save
compiled objects alongside source files. This is target validation, not a
convergence assessment for a particular dataset. Bounded mode losses can have
multiple posterior modes; check sampling diagnostics and chain agreement.

Distribution parameter conventions: [Stan Weibull distribution](https://mc-stan.org/docs/functions-reference/weibull-distribution.html)
and [Stan inverse-gamma distribution](https://mc-stan.org/docs/2_23/functions-reference/inverse-gamma-distribution.html).
