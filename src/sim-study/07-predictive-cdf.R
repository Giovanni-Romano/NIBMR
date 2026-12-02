# Compact predictive CDF grids, computed BEFORE discarding posterior draws.
# Every retained draw contributes; no draws or function closures are returned.
gud_cdf <- function(residual, family, parameters) {
  p <- as.data.frame(parameters)
  if (family == "FG") return(p$w * (-expm1(-exp(residual / p$sigma1))) +
    (1 - p$w) * exp(-exp(-residual / p$sigma2)))
  if (family == "TPSC") {
    w <- p$w
    s1 <- p$sigma * sqrt(w / (1 - w)); s2 <- p$sigma * sqrt((1 - w) / w)
    d1 <- d2 <- p$delta
  } else {
    s1 <- p$sigma1; s2 <- p$sigma2; d1 <- p$delta1; d2 <- p$delta2
    a <- log(s1) + dt(0, d2, log = TRUE); b <- log(s2) + dt(0, d1, log = TRUE)
    w <- exp(a - log_add_exp(a, b))
  }
  ifelse(residual < 0, 2 * w * pt(residual / s1, d1),
    w + 2 * (1 - w) * (pt(residual / s2, d2) - .5))
}

gud_cdf_bounds <- function(family, parameters, tail_prob = 1e-5) {
  # Bounds for the pooled error CDF. Combining these with the most extreme
  # centered predictor draw also bounds every observation's predictive tails.
  F <- function(x) mean(gud_cdf(matrix(x, nrow(parameters), 1L), family, parameters))
  low <- -1; high <- 1
  while (F(low) > tail_prob && is.finite(2 * low)) low <- 2 * low
  while (F(high) < 1 - tail_prob && is.finite(2 * high)) high <- 2 * high
  c(low, high)
}

smoothed_ald_cdf_table <- function(sigma, eps) {
  # Sigma has an intercept-only predictor in the current M1 specifications.
  # On t = residual/(2*sigma^2), compute each draw's symmetric CDF once.
  b <- 2 * sigma^2; z <- sqrt(eps) / b
  grid <- seq(0, 35 + 10 * sqrt(max(z)), length.out = 2049L)
  density <- exp(smoothed_ald_log_density(outer(b, grid), sigma, eps) + log(b))
  increments <- (density[, -1L, drop = FALSE] + density[, -ncol(density), drop = FALSE]) *
    (grid[2] - grid[1]) / 2
  mass <- cbind(0, t(apply(increments, 1L, cumsum)))
  mass <- mass / (2 * mass[, ncol(mass)])
  list(scale = b, step = grid[2] - grid[1], mass = mass)
}

smoothed_ald_cdf <- function(residual, table) {
  S <- nrow(residual); K <- ncol(table$mass)
  position <- pmin(abs(residual) / table$scale / table$step, K - 1)
  low <- floor(position) + 1L; fraction <- position - (low - 1L)
  row <- row(residual)
  a <- table$mass[row + (low - 1L) * S]
  b <- table$mass[row + (pmin(low + 1L, K) - 1L) * S]
  matrix(.5 + sign(residual) * (a + fraction * (b - a)), S)
}

predictive_cdf_grid <- function(eta, cdf, error_bounds, response, grid_N = 201L,
                                error_scale = diff(error_bounds) / 40) {
  # F_j(y) = mean_s F_error,s(y - eta[s,j]). The same draw row supplies both
  # the predictor and any native error parameters; averaging them separately
  # would lose their posterior dependence.
  stopifnot(grid_N >= 3L, grid_N == floor(grid_N))
  location <- colMeans(eta)
  spread <- range(sweep(eta, 2L, location))
  bounds <- range(c(spread + error_bounds, response - location))
  # A sinh grid keeps more resolution near the predictor than in distant tails.
  # Its spacing can be nonuniform; use the actual y coordinates for CRPS.
  scale <- max(error_scale, .Machine$double.eps)
  offset <- sort(unique(c(0, scale * sinh(seq(asinh(bounds[1] / scale), asinh(bounds[2] / scale), length.out = grid_N)))))
  value <- matrix(NA_real_, length(offset), ncol(eta))
  for (j in seq_len(ncol(eta))) for (first in seq.int(1L, length(offset), by = 32L)) {
    i <- seq.int(first, min(length(offset), first + 31L))
    residual <- outer(-eta[, j], location[j] + offset[i], "+")
    value[i, j] <- colMeans(cdf(residual))
  }
  list(offset = offset, location = location, cdf = value,
    test_point = seq_len(ncol(eta)), response = response,
    endpoint_cdf = value[c(1L, nrow(value)), , drop = FALSE],
    n_posterior_draws = nrow(eta))
}

predictive_cdf <- function(x, object, test_point = 1L) {
  # Approximate CDF from the retained grid. Beyond its endpoints use 0/1;
  # endpoint_cdf records the tail probabilities omitted by this approximation.
  approx(object$location[test_point] + object$offset, object$cdf[, test_point],
    xout = x, yleft = 0, yright = 1)$y
}

# CRPS of the saved, linearly interpolated CDF (0/1 outside the grid).
# Split at the observation and integrate each squared linear piece exactly.
# This respects uneven spacing and avoids quadrature across the indicator jump.
predictive_crps <- function(object, response = object$response) {
  stopifnot(length(response) == ncol(object$cdf), all(is.finite(response)))
  vapply(seq_along(response), function(j) {
    y <- response[j] - object$location[j]
    x <- sort(unique(c(object$offset, pmax(min(object$offset), pmin(max(object$offset), y)))))
    F <- approx(object$offset, object$cdf[, j], xout = x)$y
    right <- head(x, -1L) >= y
    a <- head(F, -1L) - right; b <- tail(F, -1L) - right
    sum(diff(x) * (a^2 + a*b + b^2) / 3) +
      max(min(x) - y, 0) + max(y - max(x), 0)
  }, numeric(1))
}

# Also works on saved test results, without posterior draws or refitting.
# Older results without CDF grids retain NA for unavailable CRPS values.
add_crps_scores <- function(object) {
  metrics <- c(nrd0 = "CRPS", native = "CRPS", ssvkernel = "CRPS_ssvkernel")
  columns <- c("CRPS", if ("log_score_ssvkernel" %in% names(object$scores)) "CRPS_ssvkernel")
  for (metric in columns) {
    if (!metric %in% names(object$scores)) object$scores[[metric]] <- NA_real_
    if (!is.null(object$ind_scores) && !metric %in% names(object$ind_scores))
      object$ind_scores[[metric]] <- NA_real_
  }
  for (model in names(object$predictive_CDF)) {
    for (method in names(object$predictive_CDF[[model]])) {
      metric <- metrics[[method]]
      grid <- object$predictive_CDF[[model]][[method]]
      score <- predictive_crps(grid)
      object$scores[object$scores$model == model, metric] <- mean(score)
      if (!is.null(object$ind_scores)) {
        i <- which(object$ind_scores$model == model)
        object$ind_scores[i, metric] <- score[match(object$ind_scores$test_point[i], grid$test_point)]
      }
    }
  }
  object
}
