# Shared NIL calibration: the R sampler and Stan backend use the same folds,
# objective, gradient, retries and the implemented 1/2 numerator. Extracted without changing
# the original arithmetic or RNG order.
calibrate_nils_uilc <- function(X, y, beta0, k, c, freq = rep(1, nrow(X)),
                           link = identity, link_prime = function(x) rep(1, length(x)),
                           K_fold = 10L, seed = NULL, verbose = 0,
                           optim_warn = FALSE, optim_retry = TRUE, optim_retry_factor = 5,
                           cv_optim_control = list(maxit = 100L, reltol = sqrt(.Machine$double.eps)),
                           optim_ntry_cv = 5L, cv_analytic_gradient = TRUE) {
  
  n <- nrow(X); P <- ncol(X); loss_fun <- loss_asymm
  w_num <- 1 / 2
  if (!is.null(seed)) {set.seed(seed)}
  
  start_Kfold <- Sys.time()
  K <- K_fold
  if (verbose > 0) cat("Start ", K, "-fold CV. ", sep = "")
  fold_id <- sample(rep(1:K, length.out = n))
  
  cv_folds <- lapply(seq_len(K), function(f) {
    test_idx  <- which(fold_id == f)
    train_idx <- setdiff(seq_len(n), test_idx)
    
    # Reuse the same training rows/weights in the objective and its gradient.
    X_train <- X[train_idx, , drop = FALSE]
    y_train <- y[train_idx]
    freq_train <- freq[train_idx]
    
    est <- optim_with_diagnostics(
      par = beta0,
      fn = function(b) {
        lin_pred = X_train %*% b
        sum(freq_train * loss_fun(y_train - link(lin_pred), k, c))
      },
      # score_pop differentiates NEGATIVE loss, so negate it for minimization.
      # Use the actual loss k/c, without priors, w or proposal smoothing.
      # NULL preserves the previous numerical-gradient BFGS calculation.
      gr = if (cv_analytic_gradient) function(b) {
        -score_pop(seq_len(P), b, y_train, X_train, k = k, c = c,
                   freq = freq_train, link = link, link_prime = link_prime)
      } else NULL,
      method = "BFGS", control = cv_optim_control,
      retry = optim_retry, retry_factor = optim_retry_factor,
      warn = optim_warn, label = paste0("CV fold ", f, "/", K),
      ntry = optim_ntry_cv
    )
    heldout_loss <- if (est$usable) sum(freq[test_idx] * loss_fun(
      y[test_idx] - link(X[test_idx, , drop = FALSE] %*% est$par), k, c)) else NA_real_
    list(fold = f, n_train = length(train_idx), n_test = length(test_idx),
         heldout_loss = heldout_loss, optimization = est)
  })
  
  # Complete all fold diagnostics before reporting a numerical failure.
  # The error condition retains them for tryCatch() / batch-run failure logs.
  failed_folds <- which(!vapply(cv_folds, 
                                function(f) f$optimization$usable && is.finite(f$heldout_loss), 
                                logical(1)))
  if (length(failed_folds)) {
    stop(structure(list(message = paste0("CV fold(s) ", paste(failed_folds, collapse = ", "),
                                         " have no usable fit/held-out loss after optimization attempts."),
                        call = NULL, fold_id = fold_id, folds = cv_folds),
                   class = c("mode_optim_error", "error", "condition")))
  }
  
  CV <- vapply(cv_folds, function(f) f$heldout_loss, numeric(1))
  mean_cv <- sum(CV) / sum(freq)
  
  if (!is.finite(mean_cv) || mean_cv <= 0) {
    stop(structure(list(message = "CV mean loss must be finite and positive to calibrate w.",
                        call = NULL, fold_id = fold_id, folds = cv_folds),
                   class = c("mode_optim_error", "error", "condition")))
  }
  
  w <- w_num / mean_cv
  
  end_Kfold <- Sys.time()
  diff_time_kfold = round(difftime(end_Kfold, start_Kfold, units = "mins"), 2)
  
  if (verbose > 0) cat("End CV. \t", "Exec. time: ", diff_time_kfold, " mins \n\n", sep = "")
  
  list(w = w, numerator = w_num, mean_cv = mean_cv, fold_id = fold_id, folds = cv_folds,
       optim_settings = list(warn = optim_warn, retry = optim_retry,
                             retry_factor = optim_retry_factor, ntry = optim_ntry_cv,
                             control = cv_optim_control, analytic_gradient = cv_analytic_gradient))
}

# Keep UILC as the default, including its arithmetic, return value and RNG use.
# The other methods require a posterior_sampler callback; see 01c-calibration.R.
calibrate_nils <- function(..., method = c("uilc", "bissiri", "syring_martin")) {
  method <- match.arg(method)
  fun <- switch(method, uilc = calibrate_nils_uilc,
    bissiri = calibrate_nils_bissiri, syring_martin = calibrate_nils_syring_martin)
  fun(...)
}
source("src/01c-calibration.R", local = TRUE)

# MCMC SAMPLER (MAIN) ----
#' MCMC sampler (IWLS proposals) for additive mode regression with binary,
#' continuous (linear + DR-nonlinear) and spatial terms plus random intercepts.
#' This is the main sampler; a simpler no-random-effects variant is kept in the
#' deprecated MCMC_IWLS_basic_deprecated.
#'
#' Runs the full Gibbs-within-Gibbs sampler for the general additive predictor
#' (used by the bikes application and similar data). 
#' The linear predictor is
#'   eta = beta0 + X_dummy beta_d + X_cont beta_l + Z_cont beta_nl + Z_spat beta_s + u_id,
#' with u_i ~ N(0, sigma2_u) a random intercept per group and sigma2_u updated
#' under the Scale-Dependent Prior (see update_re / iwls_SDP_update). At each
#' iteration the sampler (i) IWLS-updates the intercept, each binary/linear block
#' and each DR-nonlinear block, plus the spatial coefficients in blocks of five
#' (with step/4, to lift the otherwise too-low acceptance), (ii) sweeps the random
#' intercepts and sigma2_u, (iii) samples the block variances from their
#' inverse-Gamma full conditionals, and (iv) stores the draws. The
#' generalized-Bayes weight `w` is again set by K-fold cross-validation with the
#' implemented UILC numerator w_num = 1/2. The global
#' intercept has a fixed N(intercept_mean, intercept_sd^2) prior. The historical
#' UILC arithmetic is preserved; coverage calibration is an explicit alternative.
#'
#' @param niter Integer, number of MCMC iterations.
#' @param X_dummy Numeric design matrix of binary/indicator covariates (n x q);
#'   may be NULL if there are none.
#' @param X_cont Numeric design matrix of continuous covariates (n x p), one
#'   column per linear effect.
#' @param Z_cont List or matrix of DR bases for the nonlinear continuous effects
#'   (the columns are appended to X as one block per covariate).
#' @param Z_spat Numeric matrix of DR spatial basis functions (n x s); NULL if
#'   no spatial term.
#' @param X_GMRF Design matrix for discrete regional effects (n x s), built as
#'   membership matrix %*% transformed graph basis, with identity coefficient
#'   penalty K_GMRF. Use NULL if absent; supply only one of X_GMRF and Z_spat.
#' @param id Group index vector of length n mapping each observation to a
#'   random-intercept group.
#' @param y Numeric response vector of length n.
#' @param freq Numeric vector of observation weights (default all 1). 
#'   If a single value is provided, it is replicated to all observations.
#'   If NULL, all observations are weighted equally (with 1).
#' @param link Link function mu = link(eta) (default identity).
#' @param link_prime First derivative of the link.
#' @param link_second Second derivative of the link.
#' @param k Flatness parameter k_ni of the nested interval loss for the posterior
#'   (target) distribution; passed as `k_post`.
#' @param k_deriv Flatness parameter of the smoother proposal loss (gradient/
#'   Hessian); passed as `k_deriv`.
#' @param c Differentiability parameter c_n of the nested interval loss for the
#'   posterior (target) distribution; passed as `c_post`.
#' @param c_deriv Differentiability parameter of the smoother proposal loss;
#'   passed as `c_deriv`.
#' @param d Integer vector of length p with the DR dimension per continuous
#'   covariate (nonlinear basis functions per smooth).
#' @param beta0 Numeric vector of length P = 1 + q + p + sum(d) + s of starting
#'   values for beta, including the initial intercept in beta0[1]. These are
#'   starting values, not the Gaussian intercept prior parameters.
#' @param a_tau Numeric vector (length q + p+p_nonlin + I(s>0)) of inverse-gamma shape
#'   parameters for the block variances.
#' @param b_tau Numeric vector (length q + p+p_nonlin + I(s>0)) of inverse-gamma rate
#'   parameters for the block variances.
#' @param intercept_mean Fixed finite real numeric scalar, the Gaussian prior
#'   mean for the global regression intercept beta[1].
#' @param intercept_sd Fixed finite positive real numeric scalar, the prior
#'   standard deviation for beta[1], not its variance.The intercept is not 
#'   included in tau, tau_idx or the sampled variance blocks.
#' @param theta_re Score of the SDP prior placed on the random-effects variance
#'   sigma2_u (scale of the prior).
#' @param theta_GMRF Optional SDP scale for the variance of GMRF (if present), 
#'    as returned in the `root` component of sdPrior::get_theta();
#'    only used when `X_GMRF` is non-null.
#' @param K_GMRF Penalty matrix for the transformed spatial coefficients (s x s).
#'   Supply diag(ncol(X_GMRF)), not the original graph penalty; use NULL when
#'   X_GMRF is absent.
#' @param debug Logical, reserved for extra diagnostics (currently unused).
#' @param verbose Integer verbosity level: 0 quiet, 1 progress by 10% steps,
#'   2 (or more) detailed per-`print_step` summaries.
#' @param print_step Number of iterations between verbose progress reports.
#' @param hess_eps Small positive constant used by make_negdef (default 1e-3).
#' @param step Scale multiplying the gradient in the IWLS proposal mean.
#' @param K_fold Number of folds for the CV estimate of `w` (default 50).
#' @param seed Optional RNG seed for reproducibility of the CV folds.
#' @param optim_warn Emit optimizer warnings in CV (default FALSE). Diagnostics
#'   are retained regardless of this flag; verbose controls sampler output only.
#' @param optim_retry Allow retries of failed CV optimization (default TRUE).
#' @param optim_ntry_cv Maximum total attempts per CV fold, including the first
#'   (default 5). Stop early on a usable zero-code result. Ignored when
#'   optim_retry=FALSE, which allows only one attempt.
#' @param optim_retry_factor Multiply maxit by this factor at each retry
#'   (default 5); retain the lowest finite objective across usable attempts.
#' @param cv_optim_control Controls for BFGS calibration. The initial defaults
#'   explicitly reproduce optim's maxit=100 and reltol=sqrt(machine epsilon).
#' @param cv_analytic_gradient Use the analytical training-loss gradient in
#'   calibration (default TRUE). FALSE restores BFGS numerical differentiation.
#' @param calibration Optional existing calibration list containing w; skips CV
#'   and reuses that weight, for example across simulation replicates.
#' @param calibration_method "uilc" (default), "bissiri", or "syring_martin".
#' @param calibration_control Extra arguments to calibrate_nils(), including a
#'   posterior_sampler callback and X_eval for the coverage-based methods.
#'   Changing this can change fold optima, the calibrated w and posterior draws.
#'
#' @return A list with
#'   \item{beta}{niter x P matrix of sampled coefficients (named as in X).}
#'   \item{tau}{niter x (q + p+p_nonlin + I(s>0)) matrix of sampled block
#'     standard deviations; all spatial coefficients share one spatial scale.}
#'   \item{u}{niter x n_id matrix of sampled random intercepts.}
#'   \item{sigma2u}{Vector (length niter) of sampled random-effects variances.}
#'   \item{acc_prop}{List with per-block beta acceptance (`beta`), per-group
#'     random-intercept acceptance (`re_u`) and random-effects-var acceptance
#'     (`re_sigma2u`), each divided by niter.}
#'   \item{logpost}{niter x (1 + q + p+p_nonlin + n_sp_up) matrix of log-full-conditionals.}
#'   \item{intercept_prior}{List containing the fixed Gaussian prior mean and sd.}
#'   \item{calibration}{List containing w (the estimated generalized-Bayes
#'     weight), numerator (1/2), and mean_cv (the weighted mean held-out loss).
#'     fold_id stores observation-to-fold assignments; folds stores each fold's
#'     held-out loss and complete optimization diagnostics, including retries.
#'     optim_settings$analytic_gradient records the gradient choice.
#'     Access the learning rate with calibration$w; there is no top-level w.}

# Using a discrete spatial effect
# ------------------------------
# Start with a membership matrix A: one row per observation and one column
# per region. A[i, r] is 1 when observation i belongs to region r, and 0 otherwise.
# Its columns must follow the same region order as the graph penalty K.
#
# Do not pass A directly as X_GMRF. The coefficient updates use independent
# Gaussian priors, so first transform the regional effects into coordinates
# in which their penalty is the identity matrix:
#   ee <- eigen(K, symmetric = TRUE)
#   keep <- ee$values > 1e-10 * max(ee$values)
#   V <- sweep(ee$vectors[, keep, drop = FALSE], 2,
#              sqrt(ee$values[keep]), "/")
#   X_GMRF <- A %*% V
#   K_GMRF <- diag(ncol(V))
# Then t(V) %*% K %*% V = I. For a connected graph with R regions, V has
# R - 1 columns and the regional effects V %*% beta_spatial sum to zero.
# The overall level is handled by the sampler's intercept.

# K_GMRF describes the transformed coefficients, so supply the identity here,
# not the original graph penalty K. The current Gaussian beta update assumes
# this identity penalty; an arbitrary nonidentity K_GMRF is not supported.
# theta_GMRF is get_theta(...)$root, the Weibull(0.5, theta_GMRF) scale for
# the shared spatial VARIANCE. Returned tau draws are standard deviations.
# Use id = NULL unless an additional independent random intercept is intended;
# region membership already enters through X_GMRF. Leave Z_spat = NULL.

MCMC_IWLS <- function(niter,
                      X_dummy = NULL,
                      X_cont = NULL,
                      Z_cont = NULL,
                      Z_spat = NULL,
                      X_GMRF = NULL,
                      id = NULL,
                      y,
                      freq = NULL,
                      link = function(x) x,
                      link_prime = function(x) rep(1, length(x)),
                      link_second = function(x) rep(0, length(x)),
                      k, k_deriv, c, c_deriv,
                      d, # splines dimension for every continuous covariate
                      beta0,
                      a_tau, b_tau,
                      intercept_mean = 0, intercept_sd = 100,
                      theta_re = NULL,
                      theta_GMRF = NULL, K_GMRF = NULL,
                      debug = FALSE, verbose = 0, print_step = 1000,
                      hess_eps = 1e-3,
                      step = 1,
                      K_fold = 50,
                      seed = NULL,
                      optim_warn = FALSE, optim_retry = TRUE,
                      optim_retry_factor = 5,
                      cv_optim_control = list(maxit = 100L, reltol = sqrt(.Machine$double.eps)),
                      optim_ntry_cv = 5L,
                      cv_analytic_gradient = TRUE,
                      calibration = NULL, calibration_method = "uilc",
                      calibration_control = list()) {
  
  cat("Fitting starts at: ", format(Sys.time(), "%H:%M:%S"), "\n")
  
  # If both X_GMRF and Z_spat are provided signal an error for double spatial effect
  if (!is.null(Z_spat) & !is.null(X_GMRF)){
    stop("Provide only one spatial effect design matrix. 
    User Z_spat for continuous effect and X_GMRF for discrete effect")
  }
  
  if (is.null(X_cont) && !is.null(Z_cont)) {
    stop("Z_cont is provided but X_cont is NULL.")
  }
  
  # Dimensions
  # number of binary covariates
  if (is.null(X_dummy)) {
    q = 0
  } else {
    q = ncol(X_dummy)
  }
  
  # number of continuous covariates
  p <- if (is.null(X_cont)) 0L else ncol(X_cont)
  p_nonlin <- if (is.null(Z_cont)) 0L else p
  
  
  # number of spatial covariates
  if (!is.null(Z_spat)){
    s = ncol(Z_spat)
  } else if (!is.null(X_GMRF)) {
    s = ncol(X_GMRF)
  } else {
    s = 0
  }
  n = length(y)
  
  use_re <- !is.null(id)
  
  if (use_re) {
    if (length(id) != n || anyNA(id))
      stop("id must have length length(y) and contain no missing values.")
    
    if (is.null(theta_re))
      stop("theta_re is required when id is supplied.")
  }
  
  if (!(length(d) == p)) {
    stop("Length of d must be equal to number of continuous covariates (i.e. # cols of X_cont)")
  }
  
  # Total number of regression coefficients:
  # intercept + q binary + p linear + sum(d) nonlinear basis coeffs + s for spatial (either GMRF or Splines)
  P <- 1 + q + p + sum(d) + s
  
  if (P != length(beta0)) {
    stop("Length of beta0 is not equal to total parameter dimension P")
  }
  
  if (is.null(freq)) {
    freq <- rep(1, n)
  } else if (length(freq) == 1L) {
    freq <- rep(freq, n)
  }
  
  loss_fun <- loss_asymm
  
  # Build design matrix X
  X = cbind(rep(1, n), X_dummy, X_cont, Z_cont, Z_spat, X_GMRF)
  # colnames(X) = c("Intercept", colnames(X_dummy), colnames(X_cont), 
  #                 c(sapply(1:p, function(j) paste0(colnames(X_cont)[j], "_DR", 1:d[j]))),
  #                 paste0("spatial_DR", 1:ncol(Z_spat)))
  
  # --- Estimate w ---
  # A supplied calibration reuses w, e.g. across simulation replicates. Otherwise
  # the default remains exactly the historical UILC calculation (numerator 1/2).
  if(!is.null(id) && is.null(calibration) && calibration_method!='uilc')
    stop('Calibrate random-effect predictors with an augmented design externally, then supply calibration.')
  if (is.null(calibration)) {
    args <- list(X=X,y=y,beta0=beta0,k=k,c=c,freq=freq,link=link,
                 link_prime=link_prime,seed=seed,verbose=verbose)
    if (calibration_method == "uilc") args <- c(args,list(K_fold=K_fold,
      optim_warn=optim_warn,optim_retry=optim_retry,optim_retry_factor=optim_retry_factor,
      cv_optim_control=cv_optim_control,optim_ntry_cv=optim_ntry_cv,
      cv_analytic_gradient=cv_analytic_gradient))
    args[names(calibration_control)] <- calibration_control
    calibration <- do.call(calibrate_nils,c(args,list(method=calibration_method)))
  } else if(!is.null(seed))set.seed(seed)
  w <- calibration$w
  stopifnot(length(w)==1L,is.finite(w),w>0)
  
  
  # --- Storage ---
  beta_sample <- matrix(NA_real_, nrow = niter, ncol = P)
  colnames(beta_sample) <- colnames(X)
  tau_sample <- matrix(NA_real_, nrow = niter, ncol = q + p + (!is.null(Z_cont))*p + 1*(s>0))
  # colnames(tau_sample) <- c(
  #   paste0("tau_bin", seq_len(q)),
  #   paste0("tau_lin", seq_len(p)),
  #   paste0("tau_nonlin", seq_len(p)),
  #   "tau_spat")
  
  # --- Storage for random effects ---
  # u_i ~ N(0, sigma_u^2)
  # sigma_u ~ half-t with nu_re df, location 0 and scale A_re
  # --- Storage for optional random effects ---
  id_fac <- if (use_re) match(id, unique(id)) else integer(0)
  n_id <- if (use_re) max(id_fac) else 0L
  u_sample <- if (use_re) matrix(NA_real_, nrow = niter, ncol = n_id) else NULL
  sigma2u_sample <- if (use_re) numeric(niter) else NULL
  
  
  # --- Initial values ---
  beta_curr <- unname(drop(beta0))
  tau <- rep(10, q + p + (!is.null(Z_cont))*p)
  if (!is.null(Z_spat)){
    tau <- c(tau, 10)
  } else if (!is.null(X_GMRF)){
    tau <- c(tau, 1)
  }
  
  # Maps beta[-1] to the corresponding tau component:
  # first q coefficients are binary covariates,
  # next p coefficients are linear effects,
  # next sum(d) coefficients are nonlinear groups
  # Corrected tau_idx mapping
  tau_idx <- c(
    if (q > 0) 1:q else integer(0),
    if (p > 0) (q + 1):(q + p) else integer(0),
    if (p_nonlin > 0) q + p + rep(seq_len(p), d) else integer(0),
    if (s > 0) rep(q + p + p_nonlin + 1, s) else integer(0)
  )
  
  # Initialize nonlinear blocks after their coefficient-to-variance mapping exists.
  nonlinear_tau_idx <- q + p + seq_len(p_nonlin)
  nonlinear_beta_idx <- 1L + which(tau_idx %in% nonlinear_tau_idx)
  beta_curr[nonlinear_beta_idx] <- 0
  tau[nonlinear_tau_idx] <- 1
  
  # IG shape 
  IG_size_vec <- c(rep(1, q + p), 
                   if (p_nonlin > 0) d else integer(0))
  if (s > 0 && !is.null(Z_spat)) IG_size_vec <- c(IG_size_vec, s)
  
  
  # Initial values for parameter-expanded random effects
  if (use_re) {
    sigma2u_curr <- rweibull(1, shape = 1/2, scale = theta_re)
    u_curr <- rnorm(n_id, mean = 0, sd = sqrt(sigma2u_curr))
  } else {
    sigma2u_curr <- NULL
    u_curr <- numeric(0)
  }
  
  
  
  # ---  Storage for acceptance/rejection of MH
  n_sp_up = ifelse(!is.null(X_GMRF), 1, floor(s / 5) + 1*(s %% 5 > 0))
  acc <- rep(0L, 1 + q + p + (!is.null(Z_cont))*p + n_sp_up)
  acc_tmp <- acc
  
  acc_re_u <- rep(0L, n_id)
  acc_re_sigma2u  <- 0L
  acc_re_u_tmp <- acc_re_u
  acc_re_sigma2u_tmp  <- acc_re_sigma2u
  
  # Acceptance counter for the SDP spatial-variance update (only used when a
  # discrete spatial effect X_GMRF is supplied; otherwise stays 0 and is not 
  # reported).
  
  acc_spat_sdp <- if (!is.null(X_GMRF)) {0L} else {NULL}
  acc_spat_sdp_tmp <- acc_spat_sdp
  
  logpost_sample <- matrix(NA_real_, nrow = niter, ncol = length(acc))
  
  
  
  # --- Precompute outer X ---
  X2 <- X^2
  
  # Elapsed time initialization
  time_start = time_last = Sys.time()
  cat("Start Gibbs of ", niter, " iterations \n", sep = "")
  
  # --- MCMC loop ---
  for (m in seq_len(niter)) {
    
    if (verbose == 1 && m %% max(1, floor(niter / 10)) == 0) {
      cat(round(100 * m / niter), "%\t")
    }
    
    u_obs <- if (use_re) u_curr[id_fac] else numeric(n)
    
    # --- IWLS update for beta ---
    ## --- Update intercept ---
    up <- iwls_beta_update(
      idx = 1,
      beta_curr = beta_curr,
      u_curr = u_obs,
      y = y, X = X, X2 = X2,
      freq = freq,
      link = link, link_prime = link_prime, link_second = link_second,
      k_post = k, k_deriv = k_deriv,
      c_post = c, c_deriv = c_deriv, 
      w = w,
      tau = tau, tau_idx = tau_idx,
      intercept_mean = intercept_mean, intercept_sd = intercept_sd,
      hess_eps = hess_eps,
      step = step
    )
    beta_curr <- up$beta
    # alfa_sample[m, 1] <- exp(min(up$log_alpha, 0))
    logpost_sample[m, 1] <- up$logpost
    acc[1] <- acc[1] + up$accepted
    acc_tmp[1] <- acc_tmp[1] + up$accepted
    
    ## --- Update binary covariates ---
    if (!is.null(X_dummy)){
      for (j_bin in 1:q){
        idx = 1+j_bin
        up <- iwls_beta_update(
          idx = idx,
          beta_curr = beta_curr,
          u_curr = u_obs,
          y = y, X = X, X2 = X2,
          freq = freq,
          link = link, link_prime = link_prime, link_second = link_second,
          k_post = k, k_deriv = k_deriv,
          c_post = c, c_deriv = c_deriv, 
          w = w,
          tau = tau, tau_idx = tau_idx,
          intercept_mean = intercept_mean, intercept_sd = intercept_sd,
          hess_eps = hess_eps,
          step = step
        )
        beta_curr <- up$beta
        logpost_sample[m, 1+j_bin] <- up$logpost
        acc[1+j_bin] <- acc[1+j_bin] + up$accepted
        acc_tmp[1+j_bin] <- acc_tmp[1+j_bin] + up$accepted
      }
    }
    
    ## --- Block update for each continuous covariate (linear effect) ---
    if (!is.null(X_cont)){
      for (j_cont in 1:p){
        idx = 1+q+j_cont
        up <- iwls_beta_update(
          idx = idx,
          beta_curr = beta_curr,
          u_curr = u_obs,
          y = y, X = X, X2 = X2,
          freq = freq,
          link = link, link_prime = link_prime, link_second = link_second,
          k_post = k, k_deriv = k_deriv,
          c_post = c, c_deriv = c_deriv, 
          w = w,
          tau = tau, tau_idx = tau_idx,
          intercept_mean = intercept_mean, intercept_sd = intercept_sd,
          hess_eps = hess_eps,
          step = step
        )
        beta_curr <- up$beta
        logpost_sample[m, 1+q+j_cont] <- up$logpost
        acc[1+q+j_cont] <- acc[1+q+j_cont] + up$accepted
        acc_tmp[1+q+j_cont] <- acc_tmp[1+q+j_cont] + up$accepted
      }
    }
    
    ## --- Block update for each continuous covariate (NON-linear effect) ---
    if (!is.null(Z_cont)){
      for (j_DR in 1:p_nonlin){
        idx.b = (1+q+p) + (sum(d[1:j_DR])-d[j_DR]) + 1
        idx.e = idx.b+d[j_DR]-1
        idx = idx.b:idx.e
        up <- iwls_beta_update(
          idx = idx,
          beta_curr = beta_curr,
          u_curr = u_obs,
          y = y, X = X, X2 = X2,
          freq = freq,
          link = link, link_prime = link_prime, link_second = link_second,
          k_post = k, k_deriv = k_deriv,
          c_post = c, c_deriv = c_deriv, 
          w = w,
          tau = tau, tau_idx = tau_idx,
          intercept_mean = intercept_mean, intercept_sd = intercept_sd,
          hess_eps = hess_eps,
          step = step
        )
        beta_curr <- up$beta
        logpost_sample[m, 1+q+p+j_DR] <- up$logpost
        acc[1+q+p+j_DR] <- acc[1+q+p+j_DR] + up$accepted
        acc_tmp[1+q+p+j_DR] <- acc_tmp[1+q+p+j_DR] + up$accepted
      }
    }
    
    
    ## --- Multi-blocks update for spatial effect ---
    if (!is.null(Z_spat)) {
      idx.e = 1 + q + p + sum(d)
      
      for (r in 1:n_sp_up){
        
        idx.b = idx.e + 1
        idx.e = min(idx.b + 4, P)
        idx = idx.b:idx.e
        
        up <- iwls_beta_update(
          idx = idx,
          beta_curr = beta_curr,
          u_curr = u_obs,
          y = y, X = X, X2 = X2,
          freq = freq,
          link = link, link_prime = link_prime, link_second = link_second,
          k_post = k, k_deriv = k_deriv,
          c_post = c, c_deriv = c_deriv,
          w = w,
          tau = tau, tau_idx = tau_idx,
          intercept_mean = intercept_mean, intercept_sd = intercept_sd,
          hess_eps = hess_eps,
          step = step/4
        )
        beta_curr <- up$beta
        logpost_sample[m, 1+q+p+p_nonlin+r] <- up$logpost
        acc[1+q+p+p_nonlin+r] <- acc[1+q+p+p_nonlin+r] + up$accepted
        acc_tmp[1+q+p+p_nonlin+r] <- acc_tmp[1+q+p+p_nonlin+r] + up$accepted
      }
    }
    
    # Single block update for spatial effects (acc. prob. too low)
    # idx.b = idx.e + 1
    # idx.e = idx.e + s
    # idx = idx.b:idx.e
    # 
    # up <- iwls_beta_update(
    #   idx = idx,
    #   beta_curr = beta_curr,
    #   u_curr = u_curr[id_fac],
    #   y = y, X = X, X2 = X2,
    #   freq = freq,
    #   link = link, link_prime = link_prime, link_second = link_second,
    #   k_post = k, k_deriv = k_deriv,
    #   c_post = c, c_deriv = c_deriv, 
    #   w = w,
    #   tau = tau, tau_idx = tau_idx,
    #   intercept_mean = intercept_mean, intercept_sd = intercept_sd,
    #   hess_eps = hess_eps,
    #   step = step/4
    # )
    # beta_curr <- up$beta
    # logpost_sample[m, 1+q+p+p_nonlin+1] <- up$logpost
    # acc[1+q+p+p_nonlin+1] <- acc[1+q+p+p_nonlin+1] + up$accepted
    # acc_tmp[1+q+p+p_nonlin+1] <- acc_tmp[1+q+p+p_nonlin+1] + up$accepted
    
    ## --- Update for discrete spatial effect ---
    if (!is.null(X_GMRF)) {
      
      idx.b <- 1 + q + p + sum(d) + 1
      idx.e <- P
      idx <- idx.b:idx.e
      
      up <- iwls_beta_update(
        idx = idx,
        beta_curr = beta_curr,
        u_curr = u_obs,
        y = y, X = X, X2 = X2,
        freq = freq,
        link = link, link_prime = link_prime, link_second = link_second,
        k_post = k, k_deriv = k_deriv,
        c_post = c, c_deriv = c_deriv,
        w = w,
        tau = tau, tau_idx = tau_idx,
        intercept_mean = intercept_mean, intercept_sd = intercept_sd,
        hess_eps = hess_eps,
        step = step/4
      )
      beta_curr <- up$beta
      logpost_sample[m, 1+q+p+p_nonlin+1] <- up$logpost
      acc[1+q+p+p_nonlin+1] <- acc[1+q+p+p_nonlin+1] + up$accepted
      acc_tmp[1+q+p+p_nonlin+1] <- acc_tmp[1+q+p+p_nonlin+1] + up$accepted
      
    }
    
    # Save updated beta after full update
    beta_sample[m, ] <- beta_curr
    
    
    # --- Random intercept update ---
    if (use_re){
      up_re <- update_re(
        u = u_curr, sigma2_u = sigma2u_curr, id = id,
        theta = theta_re,
        X = X, y = y, freq = freq,
        beta = beta_curr,
        link = link, link_prime = link_prime, link_second = link_second,
        k_post = k, k_deriv = k_deriv, c_post = c, c_deriv = c_deriv,
        w = w,
        hess_eps = hess_eps,
        step = step)
      
      # Update current values for rand. eff.
      u_curr <- up_re$u
      sigma2u_curr <- up_re$sigma2_u
      
      # Save sampled values for rand. eff.
      u_sample[m, ] <- u_curr
      sigma2u_sample[m] <- sigma2u_curr
      
      # Save acceptance rates for rand. eff.
      acc_re_u_tmp <- acc_re_u_tmp + up_re$acc_u
      acc_re_u <- acc_re_u + up_re$acc_u
      acc_re_sigma2u_tmp <- acc_re_sigma2u_tmp + up_re$acc_sigma
      acc_re_sigma2u <- acc_re_sigma2u + up_re$acc_sigma
    }
    
    
    
    # --- Update tau ---
    for (j in seq_len(q + p + p*(!is.null(Z_cont)) + 1*(s>0))) {
      beta_tmp <- beta_sample[m, 1 + which(tau_idx == j)]
      
      # Spatial block: if an SDP penalty was supplied, update the single shared
      # spatial variance with the Scale-Dependent Prior (Klein & Kneib 2016)
      # instead of the inverse-gamma full conditional. All other blocks keep
      # their conjugate IG full conditional.
      if (s > 0 && j == (q + p + p*(!is.null(Z_cont)) + 1) && !is.null(X_GMRF)) {
        if (is.null(theta_GMRF)) stop("theta_GMRF required when X_GMRF is supplied")
        up_tau <- iwls_SDP_update(
          log_tau2 = log(tau[j]^2),
          K = K_GMRF, rank_K = s,
          beta = beta_curr[1 + q + p + sum(d) + 1:s], theta = theta_GMRF
        )
        var_sample <- exp(up_tau$log_tau2)      # tau[j]^2 on original scale
        acc_spat_sdp <- acc_spat_sdp + up_tau$accepted
        acc_spat_sdp_tmp <- acc_spat_sdp_tmp + up_tau$accepted
      } else {
        var_sample = 1 / rgamma(1,
                                shape = a_tau[j] + IG_size_vec[j] / 2,
                                rate  = b_tau[j] + sum(beta_tmp^2) / 2)
      }
      
      tau_sample[m, j] <- sqrt(var_sample)
    }
    
    tau <- tau_sample[m, ]
    
    if (verbose == 2 && (m %% print_step == 0)) {
      now = Sys.time()
      diff_time_start = round(difftime(now, time_start, units = "mins"), 2)
      diff_time_last = round(difftime(now, time_last, units = "mins"), 2)
      clock_time = format(Sys.time(), "%H:%M:%S")
      cat("iter = ", m, "\n",
          "print clock time: ", clock_time, " | ",
          "last ", print_step, " iter time: ", diff_time_last, " mins | ", 
          "total exe time: ", diff_time_start, " mins \n",
          "acc rate (last ", print_step, ") = ", paste(round(acc_tmp / print_step, 3), collapse = " "), "\n",
          if (use_re) paste0("acc rate re [quartiles] (last ", print_step, ") = ",
                             paste(round(quantile(acc_re_u_tmp / print_step, probs = c(0, 0.25, 0.5, 0.75, 1)), 3), collapse = " "),
                             "\n", "acc rate re var (last ", print_step, ") = ", round(acc_re_sigma2u_tmp / print_step, 3), "\n"),
          "acc rate tau GMFR (last ", print_step, ") = ", paste(round(acc_spat_sdp_tmp / print_step, 3), collapse = " "), "\n",
          ifelse(verbose > 2, paste0(" | logpost = ", round(logpost_sample[m], 3)), ""),
          "\n\n\n",
          sep = "")
      time_last = now
      acc_tmp <- rep(0L, length(acc))
      acc_re_u_tmp <- rep(0L, n_id)
      acc_re_sigma2u_tmp <- 0L
      acc_spat_sdp_tmp <- 0L
    }
  }
  
  list(
    beta = beta_sample,
    tau = tau_sample,
    u = u_sample,
    sigma2u = sigma2u_sample,
    acc_prop = list(beta = acc / niter, 
                    re_u = if (use_re) acc_re_u / niter else NULL,
                    re_sigma2u = if (use_re) acc_re_sigma2u / niter else NULL,
                    spat_sdp = if (is.null(K_GMRF)) NULL else acc_spat_sdp / niter),
    logpost = logpost_sample,
    intercept_prior = list(mean = intercept_mean, sd = intercept_sd),
    calibration = calibration
  )
}

# DEPRECATED SAMPLER (MCMC_IWLS_basic_deprecated) ----
#' DEPRECATED. MCMC sampler (IWLS proposals) for mode regression on a single
#' additive predictor, without random effects. DO NOT USE for new analyses.
#' Historical flat-intercept implementation: it has not been updated to pass
#' the Gaussian intercept prior arguments now required by iwls_beta_update(),
#' and is not compatible with the current shared helper interface.
#'
#' Superseded by MCMC_IWLS_bikes, the main sampler, which also handles binary,
#' continuous (linear + DR-nonlinear) and spatial terms plus random intercepts;
#' kept only for the earlier simulation-study scripts and for reference.
#'
#' Runs the Gibbs-within-Gibbs sampler of the notes for the model that has no
#' random effects.
#' At each iteration it (i) updates the intercept and each coefficient block
#' (one linear plus one DR-nonlinear block per continuous covariate) with 
#' iwls_beta_update, (ii) samples the block-specific variances tau_j^2 
#' from their inverse-Gamma full conditionals (conjugate inverse-gamma with 
#' shape a_tau[j]+size/2 and rate b_tau[j]+sum(beta_tmp^2)/2), and 
#' (iii) stores the draws.
#'
#' The generalized-Bayes weight `w` is estimated by K-fold cross-validation of
#' the empirical loss: with the unit-information-loss criterion (UILC) the
#' numerator is the number of informative (prior-tasked) coefficients divided
#' by 2, i.e. w_num = (p + sum(d))/2 = (P - 1)/2, divided by the average
#' out-of-sample loss (see the BMR_NIL notes, UILC section).
#'
#' @param niter Integer, number of MCMC iterations.
#' @param X Numeric design matrix Phi = (1, x, Z), n x P with P = 1 + p + sum(d).
#' @param y Numeric response vector of length n.
#' @param k Flatness parameter k_ni of the nested interval loss for the posterior
#'   (target) distribution. Passed as the `k_post` argument of iwls_beta_update.
#' @param k_deriv Flatness parameter used only for the smoother proposal loss
#'   (gradient/Hessian), passed to iwls_beta_update.
#' @param c Differentiability parameter c_n of the nested interval loss for the
#'   posterior (target) distribution. Passed as the `c_post` argument.
#' @param c_deriv Differentiability parameter used only for the smoother proposal
#'   loss, passed to iwls_beta_update.
#' @param p Number of continuous covariates (linear + nonlinear DR blocks).
#' @param d Integer vector of length p with the DR dimension per covariate
#'   (number of nonlinear basis functions per smooth).
#' @param beta0 Numeric vector of length P with starting values for beta.
#' @param a_tau Numeric vector (length p+p_nonlin) of inverse-gamma shape parameters
#'   for the block variances.
#' @param b_tau Numeric vector (length p+p_nonlin) of inverse-gamma rate parameters.
#' @param debug Logical, reserved for extra diagnostics (currently unused).
#' @param verbose Integer verbosity level: 0 quiet, 1 progress by 10% steps,
#'   2 per-`print_step` summaries.
#' @param print_step Number of iterations between verbose progress reports.
#' @param hess_eps Small positive constant used by make_negdef (default 1e-3).
#' @param K_fold Number of folds for the CV estimate of `w` (default 50).
#' @param seed Optional RNG seed for reproducibility of the CV folds.
#'
#' @return A list with
#'   \item{beta}{niter x P matrix of sampled coefficients (named columns).}
#'   \item{tau}{niter x (p+p_nonlin) matrix of sampled block standard deviations.}
#'   \item{acc_prop}{Vector of per-block acceptance rates.}
#'   \item{logpost}{niter x (1+p) matrix of log-full-conditionals per update.}
#'   \item{w}{The estimated generalized-Bayes weight.}
MCMC_IWLS_basic_deprecated <- function(niter,
                                       X, y, 
                                       k, k_deriv, c, c_deriv,
                                       p, d, beta0,
                                       a_tau, b_tau,
                                       debug = FALSE, verbose = FALSE, print_step = 1000,
                                       hess_eps = 1e-3,
                                       K_fold = 50,
                                       seed = NULL) {
  
  # Total number of regression coefficients:
  # intercept + p linear + sum(d) nonlinear basis coeffs
  P <- 1 + p + sum(d)
  
  if (P != length(beta0)) {
    stop("Length of beta0 is not equal to total parameter dimension P")
  }
  
  n <- nrow(X)
  loss_fun <- loss_asymm
  
  
  # --- Estimate w ---
  # Generalized Bayes (Bissiri, Holmes & Walker 2016, JRSSB).
  # Unit-information-loss criterion (UILC): set w so ONE observation
  # carries the same "information" as the unit-information prior.
  #
  # Closed-form UILC numerator (see BMR_NIL notes, Section on w/ UILC):
  #   w_num = E_beta[ log pi(beta.hat^prior) / pi(beta) ]
  #         = (number of informative coefficients) / 2.
  # Each independent Gaussian N(0, tau_j^2) coefficient contributes
  # E[ beta_j^2 / (2 tau_j^2) ] = 1/2 to this expectation; the flat
  # intercept prior contribution cancels (intercept has no prior).
  #
  # For this sampler the informative coefficients are the p linear slope
  # coefficients plus the sum(d) nonlinear DR-basis coefficients, so
  #   w_num = (p + sum(d)) / 2.
  # Equivalently w_num = (P - 1) / 2, since P = 1 + p + sum(d) counts exactly
  # one flat intercept plus those informative coefficients.
  w_num <- (p + sum(d)) / 2
  if (!is.null(seed)) {set.seed(seed)}
  
  K <- K_fold
  if (verbose > 0) cat("Start ", K, "-fold CV. \t", sep = "")
  fold_id <- sample(rep(1:K, length.out = n))
  
  CV <- sapply(1:K, function(f) {
    test_idx  <- which(fold_id == f)
    train_idx <- setdiff(seq_len(n), test_idx)
    
    est <- optim(
      par = beta0,
      fn = function(b) {
        sum(loss_fun(y[train_idx] - X[train_idx, , drop = FALSE] %*% b, k, c))
      },
      method = "L-BFGS-B"
    )$par
    
    sum(loss_fun(y[test_idx] - X[test_idx, , drop = FALSE] %*% est, k, c))
  })
  
  mean_cv <- sum(CV) / n
  w <- w_num / mean_cv
  
  if (verbose > 0) cat("End CV.\n\n")
  
  
  # --- Storage ---
  beta_sample <- matrix(NA_real_, nrow = niter, ncol = P)
  colnames(beta_sample) <- c(
    "beta0",
    paste0("beta_lin", seq_len(p)),
    unlist(lapply(seq_len(p), function(i) {
      paste0("beta_nonlin", i, ".", seq_len(d[i]))
    }))
  )
  
  tau_sample <- matrix(NA_real_, nrow = niter, ncol = 2 * p)
  colnames(tau_sample) <- c(
    paste0("tau_lin", seq_len(p)),
    paste0("tau_nonlin", seq_len(p))
  )
  
  # alfa_sample <- matrix(NA_real_, nrow = niter, ncol = 1+p)
  logpost_sample <- matrix(NA_real_, nrow = niter, ncol = 1+p)
  
  
  # --- Initial values ---
  beta_curr <- drop(beta0)
  tau <- rep(10, 2 * p)
  
  # Maps beta[-1] to the corresponding tau component:
  # first p coefficients are linear effects,
  # next sum(d) coefficients are nonlinear groups
  tau_idx <- c(1:p, p + rep(seq_len(p), d))
  
  acc <- rep(0L, 1+p)
  acc_tmp <- rep(0L, 1+p)
  
  # --- Precompute outer X ---
  X2 <- X^2
  
  # --- MCMC loop ---
  for (m in seq_len(niter)) {
    
    if (verbose == 1 && m %% max(1, floor(niter / 10)) == 0) {
      cat(round(100 * m / niter), "%\t")
    }
    
    # --- IWLS update for beta ---
    
    ## --- Update intercept ---
    up <- iwls_beta_update(
      idx = 1,
      beta_curr = beta_curr,
      X = X, y = y, X2 = X2,
      k_post = k, k_deriv = k_deriv,
      c_post = c, c_deriv = c_deriv, 
      w = w,
      tau = tau, tau_idx = tau_idx,
      hess_eps = hess_eps
    )
    beta_curr <- up$beta
    # alfa_sample[m, 1] <- exp(min(up$log_alpha, 0))
    logpost_sample[m, 1] <- up$logpost
    acc[1] <- acc[1] + up$accepted
    acc_tmp[1] <- acc_tmp[1] + up$accepted
    
    ## --- Block update for each function/covariate ---
    for (j in 1:p){
      idx.b = 2+p+sum(d[1:j])-d[j]
      idx.e = idx.b+d[j]-1
      idx = c(1+j, idx.b:idx.e)
      up <- iwls_beta_update(
        idx = idx,
        beta_curr = beta_curr,
        X = X, y = y, X2 = X2,
        k_post = k, k_deriv = k_deriv,
        c_post = c, c_deriv = c_deriv, 
        w = w,
        tau = tau, tau_idx = tau_idx,
        hess_eps = hess_eps
      )
      beta_curr <- up$beta
      # alfa_sample[m, j+1] <- exp(min(up$log_alpha, 0))
      logpost_sample[m, j+1] <- up$logpost
      acc[j+1] <- acc[j+1] + up$accepted
      acc_tmp[j+1] <- acc_tmp[j+1] + up$accepted
    }
    
    # Save updated beta after full update
    beta_sample[m, ] <- beta_curr
    
    
    # --- Update tau ---
    for (j in seq_len(2 * p)) {
      beta_tmp <- beta_sample[m, 1 + which(tau_idx == j)]
      
      var_sample = 1 / rgamma(1,
                              shape = a_tau[j] + c(rep(1, p), d)[j] / 2,
                              rate  = b_tau[j] + sum(beta_tmp^2) / 2
      )
      
      tau_sample[m, j] <- sqrt(var_sample)
    }
    
    tau <- tau_sample[m, ]
    
    if (verbose == 2 && (m %% print_step == 0)) {
      # cat("iter =", m,
      #     "| acc rate =", round(acc / m, 3),
      #     "| alpha =", round(alfa_sample[m], 3),
      #     "| logpost =", round(logpost_sample[m], 3), "\n")
      cat("iter =", m,
          "| acc rate (last 1k) =", round(acc_tmp / print_step, 3),
          # "| alpha mean (last 1k) =", round(colMeans(alfa_sample[(m-print_step+1):m, ]), 3),
          "| acc rate =", round(acc / m, 3),
          # "| alpha mean =", round(mean(alfa_sample, na.rm = T), 3),
          "| logpost =", round(logpost_sample[m], 3),
          "\n")
      acc_tmp <- rep(0L, p+1)
    }
  }
  
  list(
    beta = beta_sample,
    tau = tau_sample,
    acc_prop = acc / niter,
    # alfa = alfa_sample,
    logpost = logpost_sample,
    w = w
  )
}
