# Keep the user's ssvkernel implementation isolated: its helper names are
# generic, and it expects these pracma imports to be available.
adaptive_kernel <- local({
  kernel <- NULL
  function(...) {
    if (is.null(kernel)) {
      e <- new.env(parent = environment())
      for (name in c("interp1", "cumtrapz", "histc", "disp", "zeros"))
        e[[name]] <- getExportedValue("pracma", name)
      sys.source("src/ssvkernel.R", e)
      kernel <<- e$ssvkernel
    }
    kernel(...)
  }
})

adaptive_raw_log_density <- function(x, kde, chunk_size = 256L) {
  out <- numeric(length(x))
  for (first in seq.int(1L, length(x), by = chunk_size)) {
    i <- seq.int(first, min(length(x), first + chunk_size - 1L))
    # Bandwidth depends on evaluation location (the supplied balloon estimator).
    # rule=2 holds it constant at the nearest endpoint outside the training grid.
    h <- approx(kde$grid, kde$bandwidth, xout = x[i], rule = 2)$y
    kernels <- dnorm(outer(x[i], kde$residuals, "-") / h, log = TRUE) - log(h)
    out[i] <- row_log_mean_exp(kernels)
  }
  out
}

fit_adaptive_residual_kde <- function(residuals, grid_N = 500L) {
  span <- range(residuals); spacing <- diff(span) / (grid_N - 1L)
  stopifnot(is.finite(spacing), spacing > 0, grid_N >= 3L)
  extra <- max(1L, floor(sd(residuals) / spacing))
  grid <- span[1] + spacing * seq.int(-extra, grid_N - 1L + extra)
  # Bandwidth selection uses training residuals only and consumes no RNG draws.
  selected <- run_output(adaptive_kernel(residuals, grid))
  stopifnot(all(is.finite(selected$optw)), all(selected$optw > 0))
  kde <- list(residuals = residuals, grid = selected$t, bandwidth = selected$optw)
  # Variable bandwidths do not automatically integrate to one. Normalize over
  # the WHOLE line, rather than cutting the density to zero at the grid edge.
  # Beyond each endpoint h is constant, so those tail integrals are analytic.
  bounds <- range(kde$grid)
  # Split at bandwidth knots: the interpolated curve is smooth within each
  # interval, avoiding quadrature roundoff warnings at its many small corners.
  inside <- sum(vapply(seq_len(length(kde$grid) - 1L), function(i)
    integrate(function(x) exp(adaptive_raw_log_density(x, kde)), kde$grid[i], kde$grid[i + 1L],
      rel.tol = 1e-7, abs.tol = 1e-10)$value, numeric(1)))
  left <- mean(pnorm(bounds[1], residuals, kde$bandwidth[1]))
  right <- mean(pnorm(bounds[2], residuals, tail(kde$bandwidth, 1L), lower.tail = FALSE))
  kde$normalizer <- inside + left + right
  stopifnot(is.finite(kde$normalizer), kde$normalizer > 0)
  kde
}

adaptive_log_density <- function(x, kde, chunk_size = 256L) {
  adaptive_raw_log_density(x, kde, chunk_size) - log(kde$normalizer)
}

# Serializable numeric KDEs; functions stay in the script, not in the object.
# In particular, no closure can accidentally carry posterior draws into an RDS.
retain_residual_kde <- function(kde, method) {
  kde$method <- method
  if (method == "nrd0") {
    bounds <- range(kde$residuals) + c(-9, 9) * kde$bandwidth
    step <- kde$bandwidth / 16
    N <- max(2049L, ceiling(diff(bounds) / step) + 1L)
    if (N <= 16385L) kde$cdf_grid <- seq(bounds[1], bounds[2], length.out = N) else {
      # A distant residual must not stretch the cache and erase its center.
      # Skip only gaps where every Gaussian kernel has negligible tail mass.
      centers <- sort(unique(kde$residuals))
      cuts <- c(0L, which(diff(centers) > 18 * kde$bandwidth), length(centers))
      kde$cdf_grid <- unlist(lapply(seq_len(length(cuts) - 1L), function(j) {
        span <- range(centers[seq.int(cuts[j] + 1L, cuts[j + 1L])]) + c(-9, 9) * kde$bandwidth
        seq(span[1], span[2], length.out = ceiling(diff(span) / step) + 1L)
      }))
    }
    kde$cdf <- gaussian_kde_cdf(kde$cdf_grid, kde)
  } else {
    # Refine each bandwidth interval for CDF interpolation. Integration uses
    # the same normalized, full-support density as the predictive log-score.
    grid <- sort(unique(c(kde$grid, unlist(lapply(1:3, function(j)
      head(kde$grid, -1L) + j / 4 * diff(kde$grid))))))
    mass <- vapply(seq_len(length(grid) - 1L), function(i)
      integrate(function(x) exp(adaptive_log_density(x, kde)), grid[i], grid[i + 1L],
        rel.tol = 1e-7, abs.tol = 1e-10)$value, numeric(1))
    left <- mean(pnorm(min(grid), kde$residuals, kde$bandwidth[1])) / kde$normalizer
    right <- mean(pnorm(max(grid), kde$residuals, tail(kde$bandwidth, 1L), lower.tail = FALSE)) / kde$normalizer
    body <- left + c(0, cumsum(mass)) * ((1 - left - right) / sum(mass))
    low <- seq(min(grid) - 9 * kde$bandwidth[1], min(grid), length.out = 65L)[-65L]
    high <- seq(max(grid), max(grid) + 9 * tail(kde$bandwidth, 1L), length.out = 65L)[-1L]
    low_F <- vapply(low, function(x) mean(pnorm(x, kde$residuals, kde$bandwidth[1])), numeric(1)) / kde$normalizer
    high_F <- 1 - vapply(high, function(x)
      mean(pnorm(x, kde$residuals, tail(kde$bandwidth, 1L), lower.tail = FALSE)), numeric(1)) / kde$normalizer
    kde$cdf_grid <- c(low, grid, high)
    kde$cdf <- pmin(1, pmax(0, c(low_F, body, high_F)))
  }
  kde
}

gaussian_kde_cdf <- function(x, kde, chunk_size = 256L) {
  out <- numeric(length(x))
  for (first in seq.int(1L, length(x), by = chunk_size)) {
    i <- seq.int(first, min(length(x), first + chunk_size - 1L))
    out[i] <- rowMeans(pnorm(outer(x[i], kde$residuals, "-") / kde$bandwidth))
  }
  out
}

kde_pdf <- function(x, kde, log = FALSE) {
  value <- if (kde$method == "ssvkernel") adaptive_log_density(x, kde) else kde_log_density(x, kde)
  if (log) value else exp(value)
}

kde_cdf <- function(x, kde, interpolate = FALSE) {
  if (kde$method == "nrd0" && !interpolate) return(gaussian_kde_cdf(x, kde))
  # The omitted Gaussian tail mass is below floating-point accuracy. The
  # adaptive CDF uses numerical quadrature at knots, then linear interpolation.
  approx(kde$cdf_grid, kde$cdf, xout = x, yleft = 0, yright = 1)$y
}
