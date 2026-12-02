# Response prediction intervals from the same interpolated CDF used for CRPS.
# Its support is truncated to the saved endpoints, as in predictive_cdf().
cdf_grid_quantile <- function(p,x,F,right=FALSE) {
  # At a flat CDF segment, left/right select its left/right endpoint.
  # The right endpoint is useful for the lower bound of a shortest interval.
  n <- length(x)
  lower <- findInterval(p,F,left.open=!right)
  answer <- numeric(length(p))
  answer[lower==0L] <- x[1L]; answer[lower==n] <- x[n]
  inside <- which(lower>0L & lower<n)
  i <- lower[inside]
  answer[inside] <- x[i]+(p[inside]-F[i])/(F[i+1L]-F[i])*(x[i+1L]-x[i])
  answer
}

predictive_quantile <- function(p,object,test_point=1L) {
  stopifnot(all(is.finite(p)),all(p>=0 & p<=1))
  cdf_grid_quantile(p,object$location[test_point]+object$offset,object$cdf[,test_point])
}

prediction_interval_table <- function(object,bounds,level) {
  data.frame(test_point=object$test_point,response=object$response,
    level=level,lower=bounds[,1L],upper=bounds[,2L],
    covered=object$response>=bounds[,1L] & object$response<=bounds[,2L],
    width=bounds[,2L]-bounds[,1L])
}

predictive_quantile_interval <- function(object,level=.95) {
  stopifnot(length(level)==1L,is.finite(level),level>0,level<1)
  probs <- c((1-level)/2,(1+level)/2)
  bounds <- t(vapply(seq_len(ncol(object$cdf)),function(j)
    predictive_quantile(probs,object,j),numeric(2)))
  prediction_interval_table(object,bounds,level)
}

predictive_hpd_interval <- function(object,level=.95) {
  stopifnot(length(level)==1L,is.finite(level),level>0,level<1)
  bounds <- t(vapply(seq_len(ncol(object$cdf)),function(j) {
    F <- object$cdf[,j]; x <- object$offset; alpha <- 1-level
    # Q(p+level)-Q(p) is piecewise linear. Its global minimum occurs at an
    # endpoint or a knot of either quantile term; no unimodality is assumed.
    p <- sort(unique(c(0,alpha,F[F>=0 & F<=alpha],F[F>=level & F<=1]-level)))
    lower <- cdf_grid_quantile(p,x,F,right=TRUE)
    upper <- cdf_grid_quantile(p+level,x,F)
    best <- which.min(upper-lower)
    object$location[j]+c(lower[best],upper[best])
  },numeric(2)))
  prediction_interval_table(object,bounds,level)
}

# CI_hpd convention: a single shortest connected interval, not a disjoint HDR.
add_predictive_interval_scores <- function(object,level=.95,keep_intervals=TRUE) {
  stopifnot(length(level)==1L,is.finite(level),level>0,level<1)
  metrics <- c('PI_quant_coverage','PI_quant_width','PI_hpd_coverage','PI_hpd_width')
  columns <- c(metrics,if('log_score_ssvkernel'%in%names(object$scores))paste0(metrics,'_ssvkernel'))
  changed <- !is.null(object$predictive_interval_level) && object$predictive_interval_level!=level
  for(metric in columns) if(changed || !metric%in%names(object$scores))
    object$scores[[metric]] <- NA_real_
  intervals <- list()
  for(model in names(object$predictive_CDF)) {
    for(method in names(object$predictive_CDF[[model]])) {
      grid <- object$predictive_CDF[[model]][[method]]
      stopifnot(all(grid$endpoint_cdf[1L,]<(1-level)/2),
        all(grid$endpoint_cdf[2L,]>(1+level)/2))
      sets <- list(quant=predictive_quantile_interval(grid,level),
        hpd=predictive_hpd_interval(grid,level))
      suffix <- if(method=='ssvkernel')'_ssvkernel' else ''
      for(type in names(sets)) {
        interval <- sets[[type]]
        object$scores[object$scores$model==model,paste0('PI_',type,'_coverage',suffix)] <- mean(interval$covered)
        object$scores[object$scores$model==model,paste0('PI_',type,'_width',suffix)] <- mean(interval$width)
      }
      if(keep_intervals) intervals[[model]][[method]] <- sets
    }
  }
  object$predictive_interval_level <- level
  object$scores$PI_level <- level
  object$predictive_intervals <- if(keep_intervals)intervals else NULL
  object
}
