# Cross the spline construction with the likelihood, without changing M0--M5.
# TPS uses the mgcv/bamlss thin-plate space (k defaults to 10). Its coefficients
# are whitened for the existing NIL samplers; predictions use the saved map.
construct_TP_basis <- function(x, k = 10L) {
  sm <- mgcv::smoothCon(mgcv::s(x, k = k), data = data.frame(x), scale.penalty = FALSE)[[1L]]
  B <- sm$X; K <- sm$S[[1L]]; k <- ncol(B)
  C <- crossprod(cbind(1, scale(x)), B)
  V <- svd(C, nv = k)$v[, seq.int(3L, k), drop = FALSE]
  G <- crossprod(B %*% V) / length(x)
  penalty <- crossprod(V, K %*% V)
  A <- geigen::geigen(G, penalty)$vectors
  transform <- V %*% A
  Z <- B %*% transform
  # Same unit-RMS nonlinear prior convention as the original DR P-splines.
  scale <- sqrt(length(x) / sum(Z^2))
  list(Z = Z * scale, Trafo = transform * scale, smooth_object = sm,
       Gram = G, Penalty = penalty)
}

make_design_TP <- function(dat, predictor, reference = NULL, k = 10L) {
  if (is.null(reference)) reference <- make_design_M0(dat, predictor, splines = FALSE)
  dd <- reference
  dd$dr1 <- construct_TP_basis(dat$x1, k); dd$dr2 <- construct_TP_basis(dat$x2, k)
  dd$Z_cont <- cbind(dd$dr1$Z, dd$dr2$Z)
  dd$d <- c(ncol(dd$dr1$Z), ncol(dd$dr2$Z))
  dd$X <- cbind(1, dd$X_cont, dd$Z_cont, dd$X_GMRF)
  dd$spline_basis <- "thin-plate (bamlss default space); whitened, unit nonlinear RMS"
  dd
}

# Custom mgcv terms let bamlss fit the ACTUAL supplied DR columns. In
# particular, no.rescale prevents smoothCon from silently multiplying I by a
# basis-dependent constant, which would change the approved variance priors.
smooth.construct.mode_dr.smooth.spec <- function(object, data, knots) {
  object$linear <- isTRUE(object$xt$linear)
  object$dr <- object$xt$basis
  if (!object$linear && is.null(object$dr))
    object$dr <- construct_DR_basis(data[[object$term]], d = object$xt$d)
  object$X <- if (object$linear) matrix(data[[object$term]], ncol = 1L) else object$dr$Z
  # bamlss::design.construct adds 1e-5 to every penalty diagonal. Compensate
  # here so the penalty it actually fits is exactly I, as in M0/M5.
  object$S <- list(diag(1 - 1e-5, ncol(object$X)))
  object$rank <- object$bs.dim <- ncol(object$X)
  object$null.space.dim <- 0L
  object$C <- matrix(0, 0L, ncol(object$X))
  object$side.constrain <- FALSE; object$no.rescale <- TRUE
  object$xt$center <- FALSE; object$xt$before <- FALSE
  class(object) <- c("mode_dr.smooth", "mgcv.smooth")
  object
}
Predict.matrix.mode_dr.smooth <- function(object, data) {
  if (object$linear) return(matrix(data[[object$term]], ncol = 1L))
  mgcv::PredictMat(object$dr$smooth_object, data.frame(x = data[[object$term]])) %*% object$dr$Trafo
}
registerS3method("smooth.construct", "mode_dr.smooth.spec", smooth.construct.mode_dr.smooth.spec,
  envir = asNamespace("mgcv"))
registerS3method("Predict.matrix", "mode_dr.smooth", Predict.matrix.mode_dr.smooth,
  envir = asNamespace("mgcv"))

bamlss_DR_data <- function(dat, training) {
  dat$L1 <- (dat$x1 - mean(training$x1)) / sd(training$x1)
  dat$L2 <- (dat$x2 - mean(training$x2)) / sd(training$x2)
  dat
}

bamlss_DR_formula <- function(design, predictor) {
  prior <- nils_prior(design, splines = TRUE)
  a <- prior$a_tau; b <- prior$b_tau
  # bamlss reparses formula text; literal settings avoid relying on temporary
  # a/b/basis variables in the caller's environment. DR reconstruction is
  # deterministic and its fitted smooth object retains the prediction map.
  terms <- c(sprintf("s(L1,bs='mode_dr',xt=list(linear=TRUE,a=%.17g,b=%.17g))", a[1], b[1]),
    sprintf("s(L2,bs='mode_dr',xt=list(linear=TRUE,a=%.17g,b=%.17g))", a[2], b[2]),
    sprintf("s(x1,bs='mode_dr',xt=list(d=%d,a=%.17g,b=%.17g))", design$d[1], a[3], b[3]),
    sprintf("s(x2,bs='mode_dr',xt=list(d=%d,a=%.17g,b=%.17g))", design$d[2], a[4], b[4]))
  if (predictor == "X3") terms <- c(terms, "s(region,bs='mrf',xt=list(penalty=gmrf_design$K))")
  reformulate(terms, response = "y")
}

fit_bamlss_median_DR <- function(dat, predictor, design, seed = NULL) {
  schedule <- mcmc_schedule(MCMC_TOTAL_ITER, MCMC_BURNIN, MCMC_THIN)
  prior <- nils_prior(design, splines = TRUE)
  working <- bamlss_DR_data(dat, dat)
  form <- bamlss_DR_formula(design, predictor)
  if (!is.null(seed)) set.seed(seed)
  fit <- bamlss::bamlss(form, data = working, family = bamlss::ALD_bamlss(tau = .5),
    n.iter = schedule$total_iter, burnin = schedule$burnin + 1L, thin = schedule$thin)
  for (term in c("s(L1)", "s(L2)", "s(x1)", "s(x2)")) {
    sm <- fit$x$mu$smooth.construct[[term]]
    stopifnot(max(abs(sm$S[[1]] - diag(ncol(sm$X)))) < 1e-12)
  }
  out <- extract_design_draws_bamlss(fit)
  B <- out$B
  colnames(B) <- c("Intercept", "x1", "x2", paste0("x1.s", seq_len(design$d[1])),
    paste0("x2.s", seq_len(design$d[2])), if (predictor == "X3") paste0("gmrf", seq_len(gmrf_design$k)))
  assert_mcmc_draws(B, schedule$ndraws, "M1-DR")
  # Intercept, ALD scale and regional priors keep the native M1 specification.
  # Only the four continuous variance blocks are matched to M0/M5.
  list(draws = B, fhat = drop(out$X %*% colMeans(B)), fit = fit,
    continuous_prior = list(a_tau = prior$a_tau[1:4], b_tau = prior$b_tau[1:4], penalty = "identity"),
    design = list(X = out$X, full_info = fit$x, dr1 = design$dr1, dr2 = design$dr2,
      X_cont = design$X_cont, d = design$d, bamlss_dr = TRUE))
}
