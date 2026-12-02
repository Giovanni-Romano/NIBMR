# Coverage calibration for the FULL predictor: intercept plus every effect.
# A scalar w targets the weighted AVERAGE of marginal pointwise criteria.
# It does not calibrate every point separately or provide a simultaneous band.
# References and implementation choices: src/sim-study/calibration/README.md.

nils_calibration_bootstrap <- function(X, y, beta0, k, c, B = 200L,
    freq = rep(1,nrow(X)), link = identity,
    link_prime = function(x) rep(1,length(x)), seed = NULL,
    optim_control = list(maxit = 3000L,reltol = 1e-10),loss_setup=NULL,
    optim_starts=10L,full_optim_starts=optim_starts) {
  if(!is.null(seed))set.seed(seed)
  X <- as.matrix(X); n <- nrow(X); P <- ncol(X)
  freq <- rep(freq,length.out=n)
  stopifnot(length(y)==n,length(beta0)==P,B>=2L,B==as.integer(B),
    all(is.finite(X)),all(is.finite(y)),all(freq>=0),sum(freq)>0,
    optim_starts>=1L,full_optim_starts>=1L)
  estimate <- function(index,start,k_fit=k,c_fit=c,extra_start=NULL,n_starts=optim_starts) {
    xx <- X[index,,drop=FALSE]; yy <- y[index]; ff <- freq[index]
    objective <- function(b)sum(ff*loss_asymm(yy-link(drop(xx%*%b)),k_fit,c_fit))
    gradient <- function(b)-score_pop(seq_len(P),b,yy,xx,k_fit,c_fit,ff,link,link_prime)
    # NIL loss is nonconvex. Compare the supplied/previous solution with a
    # least-squares start; do not add a smoothing penalty to the M-estimator.
    ls <- lm.wfit(xx,yy,ff)$coefficients
    starts <- list(start)
    if(!is.null(extra_start))starts[[length(starts)+1L]] <- extra_start
    if(all(is.finite(ls)))starts[[length(starts)+1L]] <- unname(ls)
    scale <- max(IQR(yy-link(drop(xx%*%start)))/1.349,.Machine$double.eps)
    coefficient_scale <- scale/sqrt(P)/pmax(sqrt(colMeans(xx^2)),1e-8)
    while(length(starts)<n_starts)
      starts[[length(starts)+1L]] <- start+rnorm(P)*coefficient_scale
    fits <- lapply(starts,function(b)optim_with_diagnostics(b,objective,gradient,
      method='BFGS',control=optim_control,ntry=2L,warn=FALSE))
    usable <- vapply(fits,function(z)z$usable && z$convergence==0L,logical(1))
    if(!any(usable))stop('Loss minimization did not converge; bootstrap calibration is unavailable.')
    values <- vapply(fits,function(z)z$value,numeric(1)); values[!usable] <- Inf
    best <- fits[[which.min(values)]]
    best$start_values <- values
    best
  }
  fitted <- estimate(seq_len(n),beta0,n_starts=full_optim_starts)
  # Draw all pairs-bootstrap samples once and reuse them at every w update.
  indices <- replicate(B,sample.int(n,n,replace=TRUE))
  loss_used <- lapply(seq_len(B),function(b) {
    if(is.null(loss_setup))return(list(k=k,c=c))
    i <- indices[,b]
    loss_setup(X[i,,drop=FALSE],y[i])
  })
  fits <- lapply(seq_len(B),function(b)estimate(indices[,b],fitted$par,
    loss_used[[b]]$k,loss_used[[b]]$c,loss_used[[b]]$start))
  list(estimate=fitted$par,beta=t(matrix(vapply(fits,function(z)z$par,numeric(P)),P,B)),
    indices=indices,loss=list(k=k,c=c),
    bootstrap_loss=list(k=t(vapply(loss_used,function(z)as.numeric(z$k),numeric(2))),
      c=vapply(loss_used,function(z)z$c,numeric(1))),
    reestimated_loss=!is.null(loss_setup),optimization=list(
      full=fitted[c('value','convergence','start_values')],
      bootstrap=data.frame(value=vapply(fits,function(z)z$value,numeric(1)),
        convergence=vapply(fits,function(z)z$convergence,integer(1))),
      start_values=lapply(fits,`[[`,'start_values')),
    X=X,y=y,freq=freq,rng_kind=RNGkind()[1],
    optim_starts=optim_starts,full_optim_starts=full_optim_starts)
}

# Shortest connected intervals, matching coda::HPDinterval for unweighted draws.
# For multimodal marginals this is an interval approximation, not a disjoint
# highest-density set. Equal-tailed intervals can be selected explicitly.
nils_pointwise_intervals <- function(draws,prob=.95,weights=NULL,
                                     interval=c('hpd','quantile')) {
  interval <- match.arg(interval); draws <- as.matrix(draws)
  stopifnot(prob>0,prob<1,nrow(draws)>=2L,all(is.finite(draws)))
  if(!is.null(weights))stopifnot(length(weights)==nrow(draws),
    all(is.finite(weights)),all(weights>=0),sum(weights)>0)
  if(is.null(weights) || max(weights)-min(weights)<1e-14) {
    if(interval=='hpd')return(coda::HPDinterval(coda::as.mcmc(draws),prob=prob))
    return(t(apply(draws,2L,quantile,probs=c((1-prob)/2,(1+prob)/2),names=FALSE)))
  }
  weights <- weights/sum(weights)
  t(vapply(seq_len(ncol(draws)),function(j) {
    o <- order(draws[,j]); x <- draws[o,j]; w <- weights[o]
    positive <- w>0; x <- x[positive]; w <- w[positive]
    cumulative <- cumsum(w); cumulative[length(cumulative)] <- 1
    quant <- function(p)x[pmin(length(x),findInterval(p,cumulative,left.open=TRUE)+1L)]
    if(interval=='quantile')return(quant(c((1-prob)/2,(1+prob)/2)))
    before <- c(0,head(cumulative,-1L))
    left <- which(before<=1-prob+1e-14)
    right <- pmin(length(x),findInterval(pmin(1,before[left]+prob),
      cumulative,left.open=TRUE)+1L)
    best <- which.min(x[right]-x[left])
    c(x[left[best]],x[right[best]])
  },numeric(2)))
}

# Process evaluation rows in blocks, so a dense grid does not require a large
# draws-by-entire-grid allocation in every parallel bootstrap worker.
nils_predictor_intervals <- function(draws,X_eval,prob=.95,weights=NULL,
    interval='hpd',link=identity) {
  blocks <- split(seq_len(nrow(X_eval)),ceiling(seq_len(nrow(X_eval))/100L))
  do.call(rbind,lapply(blocks,function(g)nils_pointwise_intervals(
    link(draws%*%t(X_eval[g,,drop=FALSE])),prob,weights,interval)))
}

# The callback samples the SAME joint prior and the loss exp(-w * SUM loss).
# It accepts X,y,freq,w,k,c and returns list(draws = coefficient matrix, sampling_ok = TRUE/FALSE/NA,
# diagnostics = optional table). Hierarchical scales stay inside the sampler.
# Reweighting changes only the loss factor, never the prior or hyperprior.
nils_calibration_draws <- function(X,y,freq,w,k,c,posterior_sampler,
    link=identity,cache=NULL,reuse_draws=FALSE,min_weight_ess=.5,refresh=FALSE) {
  fit <- refresh || !reuse_draws || is.null(cache) || isFALSE(cache$sampling_ok)
  if(!fit) {
    log_weights <- -(w-cache$w)*cache$loss
    weights <- exp(log_weights-max(log_weights)); weights <- weights/sum(weights)
    weight_ess <- 1/sum(weights^2)
    fit <- weight_ess<max(100,min_weight_ess*nrow(cache$draws))
  }
  if(fit) {
    args <- list(X=X,y=y,freq=freq,w=w,k=k,c=c)
    if('refresh'%in%names(formals(posterior_sampler)))args$refresh <- refresh
    sampled <- do.call(posterior_sampler,args)
    if(is.matrix(sampled))sampled <- list(draws=sampled,sampling_ok=NA)
    stopifnot(is.matrix(sampled$draws),ncol(sampled$draws)==ncol(X),
      nrow(sampled$draws)>=2L,all(is.finite(sampled$draws)))
    eta <- link(sampled$draws%*%t(X))
    residual <- sweep(-eta,2L,y,'+')
    loss <- matrix(loss_asymm(as.numeric(residual),k,c),nrow=nrow(eta))
    cache <- list(draws=sampled$draws,loss=drop(loss%*%freq),w=w,
      sampling_ok=if(is.null(sampled$sampling_ok))NA else sampled$sampling_ok,
      diagnostics=sampled$diagnostics)
    weights <- rep(1/nrow(cache$draws),nrow(cache$draws)); weight_ess <- nrow(cache$draws)
  }
  list(cache=cache,weights=weights,weight_ess=weight_ess,refitted=fit)
}

nils_calibration_setup <- function(X,y,beta0,k,c,freq,X_eval,point_weights,
    bootstrap,B,seed,link,link_prime,optim_control,loss_setup=NULL,optim_starts=10L) {
  if(!is.null(seed))set.seed(seed)
  X <- as.matrix(X); X_eval <- as.matrix(X_eval); freq <- rep(freq,length.out=nrow(X))
  stopifnot(ncol(X_eval)==ncol(X),all(is.finite(X_eval)),
    length(point_weights)==nrow(X_eval),all(is.finite(point_weights)),
    all(point_weights>=0),sum(point_weights)>0)
  if(!is.null(loss_setup) && !is.null(bootstrap))stopifnot(isTRUE(bootstrap$reestimated_loss))
  if(is.null(bootstrap))bootstrap <- nils_calibration_bootstrap(X,y,beta0,k,c,B,
    freq,link,link_prime,optim_control=optim_control,loss_setup=loss_setup,
    optim_starts=optim_starts)
  stopifnot(identical(unname(bootstrap$X),unname(X)),identical(as.numeric(bootstrap$y),as.numeric(y)),
    identical(as.numeric(bootstrap$freq),as.numeric(freq)),
    isTRUE(all.equal(bootstrap$loss,list(k=k,c=c))))
  list(bootstrap=bootstrap,freq=freq,point_weights=point_weights/sum(point_weights))
}

calibrate_nils_bissiri <- function(X,y,beta0,k,c,posterior_sampler,
    X_eval=X,freq=rep(1,nrow(X)),alpha=.05,B=200L,bootstrap=NULL,
    ci=c('basic','percentile'),point_weights=rep(1,nrow(X_eval)),
    w_initial=1,w_bounds=c(.001,100),tol=.01,max_iter=20L,
    reuse_draws=FALSE,min_weight_ess=.5,verify=TRUE,seed=NULL,verbose=FALSE,
    link=identity,link_prime=function(x)rep(1,length(x)),
    optim_control=list(maxit=3000L,reltol=1e-10),loss_setup=NULL,optim_starts=10L) {
  ci <- match.arg(ci)
  stopifnot(alpha>0,alpha<1,length(w_bounds)==2L,all(w_bounds>0),
    w_bounds[1]<w_bounds[2],w_initial>=w_bounds[1],w_initial<=w_bounds[2])
  prepared <- nils_calibration_setup(X,y,beta0,k,c,freq,X_eval,point_weights,
    bootstrap,B,seed,link,link_prime,optim_control,loss_setup,optim_starts)
  bootstrap <- prepared$bootstrap; freq <- prepared$freq; point_weights <- prepared$point_weights
  estimate <- drop(link(X_eval%*%bootstrap$estimate))
  boot_predictor <- link(bootstrap$beta%*%t(X_eval))
  bounds <- t(apply(boot_predictor,2L,quantile,probs=c(alpha/2,1-alpha/2),names=FALSE))
  if(ci=='basic')bounds <- 2*estimate-bounds[,2:1,drop=FALSE]
  cache <- NULL; history <- list(); target <- 1-alpha
  evaluate <- function(w,refresh=FALSE) {
    p <- nils_calibration_draws(X,y,freq,w,k,c,posterior_sampler,link,
      cache,reuse_draws,min_weight_ess,refresh)
    cache <<- p$cache
    blocks <- split(seq_len(nrow(X_eval)),ceiling(seq_len(nrow(X_eval))/100L))
    pointwise <- unlist(lapply(blocks,function(g) {
      eta <- link(cache$draws%*%t(X_eval[g,,drop=FALSE]))
      inside <- sweep(eta,2L,bounds[g,1L],'>=') & sweep(eta,2L,bounds[g,2L],'<=')
      drop(crossprod(p$weights,inside))
    }),use.names=FALSE)
    value <- sum(point_weights*pointwise)
    # A posterior draw below the claimed empirical minimum disproves that
    # optimization result. Finite multistart optimization cannot prove globality.
    minimum <- bootstrap$optimization$full$value
    optimization_ok <- min(cache$loss)>=minimum-1e-5*(1+abs(minimum))
    history[[length(history)+1L]] <<- data.frame(w=w,value=value,
      difference=value-target,weight_ess=p$weight_ess,refitted=p$refitted,
      sampling_ok=cache$sampling_ok,optimization_ok=optimization_ok,verification=refresh)
    if(verbose)cat(sprintf('Bissiri: w=%.6g, posterior mass=%.4f, weight ESS=%.0f%s\n',
      w,value,p$weight_ess,if(refresh)' (fresh verification)' else ''))
    list(w=w,value=value,pointwise=pointwise,sampling_ok=cache$sampling_ok,
      optimization_ok=optimization_ok,posterior_diagnostics=cache$diagnostics)
  }
  # First look near the initial guess, avoiding unnecessary MCMC at extreme
  # weights. If that direction gives no crossing, search the other direction.
  evaluated <- list(evaluate(w_initial)); best <- evaluated[[1L]]
  crosses <- integer(0)
  preferred <- if(best$value<target)1 else -1
  for(direction in c(preferred,-preferred)) {
    if(abs(best$value-target)<=tol || length(crosses))break
    for(distance in seq_len(60L)) {
      w <- min(w_bounds[2],max(w_bounds[1],w_initial*2^(direction*distance)))
      probes <- vapply(evaluated,function(z)z$w,numeric(1))
      if(w%in%probes)break
      trial <- evaluate(w); evaluated[[length(evaluated)+1L]] <- trial
      if(abs(trial$value-target)<abs(best$value-target))best <- trial
      probes <- vapply(evaluated,function(z)z$w,numeric(1))
      evaluated <- evaluated[order(probes)]
      probes <- sort(probes); values <- vapply(evaluated,function(z)z$value,numeric(1))
      crosses <- which(head(values-target,-1L)*tail(values-target,-1L)<=0)
      if(length(crosses) || abs(best$value-target)<=tol || w%in%w_bounds)break
    }
  }
  if(length(crosses) && abs(best$value-target)>tol) {
    a <- crosses[which.min(abs(log(probes[crosses]/w_initial)))]; b <- a+1L
    lower <- probes[a]; upper <- probes[b]; lower_value <- values[a]-target
    for(iteration in seq_len(max_iter)) {
      trial <- evaluate(sqrt(lower*upper))
      if(abs(trial$value-target)<abs(best$value-target))best <- trial
      if(abs(trial$value-target)<=tol)break
      if((trial$value-target)*lower_value<=0)upper <- trial$w else {
        lower <- trial$w; lower_value <- trial$value-target
      }
    }
  }
  verified <- verify && abs(best$value-target)<=tol
  if(verified)best <- evaluate(best$w,refresh=TRUE)
  list(w=best$w,method='bissiri',numerator=NA_real_,mean_cv=NA_real_,
    target=target,criterion='average pointwise posterior mass in frequentist intervals',
    value=best$value,criterion_met=abs(best$value-target)<=tol,
    converged=abs(best$value-target)<=tol && !isFALSE(best$sampling_ok) && best$optimization_ok,
    sampling_ok=best$sampling_ok,optimization_ok=best$optimization_ok,
    history=do.call(rbind,history),
    pointwise=best$pointwise,confidence_intervals=bounds,confidence_method=ci,
    estimate=bootstrap$estimate,bootstrap=bootstrap,tolerance=tol,
    posterior_diagnostics=best$posterior_diagnostics,
    settings=list(alpha=alpha,w_bounds=w_bounds,reuse_draws=reuse_draws,verified=verified,
      reestimated_loss=isTRUE(bootstrap$reestimated_loss)))
}

nils_calibration_map <- function(indices,fun,workers,stop_on_failure=FALSE) {
  if(stop_on_failure) {
    results <- list()
    batches <- split(indices,ceiling(seq_along(indices)/(4L*workers)))
    for(batch in batches) {
      current <- nils_calibration_map(batch,fun,workers)
      results <- c(results,current)
      if(any(vapply(current,function(z)isFALSE(z$cache$sampling_ok) ||
        !z$optimization_ok,logical(1))))break
    }
    return(results)
  }
  if(workers==1L)return(lapply(indices,fun))
  stopifnot(.Platform$OS.type!='windows',RNGkind()[1]=='L\'Ecuyer-CMRG')
  result <- parallel::mclapply(indices,fun,mc.cores=workers,
    mc.preschedule=FALSE,mc.set.seed=TRUE)
  # Fork workers have independent streams. Advance the parent beyond those
  # streams before another update; no seed table or RNG restoration is used.
  stream <- get('.Random.seed',.GlobalEnv)
  for(i in seq_len(length(indices)+1L))stream <- parallel::nextRNGStream(stream)
  assign('.Random.seed',stream,.GlobalEnv)
  if(any(vapply(result,inherits,logical(1),'try-error')))stop('A bootstrap posterior calculation failed.')
  result
}

calibrate_nils_syring_martin <- function(X,y,beta0,k,c,posterior_sampler,
    X_eval=X,freq=rep(1,nrow(X)),alpha=.05,B=200L,bootstrap=NULL,
    reference=c('estimate','bootstrap_mean'),interval=c('hpd','quantile'),
    point_weights=rep(1,nrow(X_eval)),w_initial=1,w_bounds=c(.001,100),
    gain=1,power=.51,tol=.01,max_iter=30L,reuse_draws=FALSE,
    min_weight_ess=.5,verify=TRUE,seed=NULL,verbose=FALSE,workers=1L,
    link=identity,link_prime=function(x)rep(1,length(x)),
    optim_control=list(maxit=3000L,reltol=1e-10),loss_setup=NULL,optim_starts=10L) {
  reference <- match.arg(reference); interval <- match.arg(interval)
  if(workers>1L && RNGkind()[1]!='L\'Ecuyer-CMRG') {
    if(is.null(seed))stop('For parallel calibration, set.seed(...,kind="L\'Ecuyer-CMRG") once, or supply seed.')
    RNGkind('L\'Ecuyer-CMRG')
  }
  stopifnot(alpha>0,alpha<1,gain>0,power>.5,power<=1,
    length(w_bounds)==2L,all(w_bounds>0),w_bounds[1]<w_bounds[2],
    w_initial>=w_bounds[1],w_initial<=w_bounds[2])
  prepared <- nils_calibration_setup(X,y,beta0,k,c,freq,X_eval,point_weights,
    bootstrap,B,seed,link,link_prime,optim_control,loss_setup,optim_starts)
  bootstrap <- prepared$bootstrap; freq <- prepared$freq; point_weights <- prepared$point_weights
  beta_reference <- if(reference=='estimate')bootstrap$estimate else colMeans(bootstrap$beta)
  theta_reference <- drop(link(X_eval%*%beta_reference))
  cache <- vector('list',ncol(bootstrap$indices)); history <- list(); target <- 1-alpha
  evaluate <- function(w,refresh=FALSE) {
    one <- function(b) {
      index <- bootstrap$indices[,b]
      k_b <- if(is.null(bootstrap$bootstrap_loss))k else bootstrap$bootstrap_loss$k[b,]
      c_b <- if(is.null(bootstrap$bootstrap_loss))c else bootstrap$bootstrap_loss$c[b]
      p <- nils_calibration_draws(X[index,,drop=FALSE],y[index],freq[index],w,k_b,c_b,
        posterior_sampler,link,cache[[b]],reuse_draws,min_weight_ess,refresh)
      bounds <- nils_predictor_intervals(p$cache$draws,X_eval,
        1-alpha,p$weights,interval,link)
      if(verbose && (b%%10L==0L || b==length(cache)))
        cat(sprintf('  finished bootstrap index %d/%d at w=%.6g\n',b,length(cache),w))
      if(reference=='bootstrap_mean') {
        minimum <- bootstrap$optimization$bootstrap$value[b]
        candidate_loss <- min(p$cache$loss)
      } else {
        # Algorithm 1 uses the original estimate; bootstrap M-estimates are
        # not part of this reference. Test a posterior candidate against the
        # ORIGINAL objective instead of requiring unused bootstrap minima.
        beta <- p$cache$draws[which.min(p$cache$loss),]
        minimum <- bootstrap$optimization$full$value
        candidate_loss <- sum(freq*loss_asymm(y-link(drop(X%*%beta)),k,c))
      }
      optimization_ok <- candidate_loss>=minimum-1e-5*(1+abs(minimum))
      list(cache=p$cache,covered=bounds[,1L]<=theta_reference & theta_reference<=bounds[,2L],
        optimization_ok=optimization_ok,
        weight_ess=p$weight_ess,refitted=p$refitted)
    }
    results <- nils_calibration_map(seq_along(cache),one,workers,stop_on_failure=TRUE)
    evaluated_cache <- lapply(results,`[[`,'cache')
    cache[seq_along(results)] <<- evaluated_cache
    complete <- length(results)==length(cache)
    covered <- do.call(rbind,lapply(results,`[[`,'covered'))
    weight_ess <- vapply(results,`[[`,numeric(1),'weight_ess')
    refitted <- vapply(results,`[[`,logical(1),'refitted')
    # Average within each bootstrap over grid points, then over bootstraps.
    # Grid points are not independent bootstrap repetitions for the SE.
    per_bootstrap <- drop(covered%*%point_weights)
    value <- if(complete)mean(per_bootstrap) else NA_real_
    status <- vapply(evaluated_cache,function(z)z$sampling_ok,logical(1))
    sampling_ok <- if(any(!status,na.rm=TRUE))FALSE else if(anyNA(status))NA else TRUE
    optimization_ok <- all(vapply(results,`[[`,logical(1),'optimization_ok'))
    history[[length(history)+1L]] <<- data.frame(w=w,value=value,difference=value-target,
      bootstrap_se=if(complete)sd(per_bootstrap)/sqrt(length(per_bootstrap)) else NA_real_,
      min_weight_ess=min(weight_ess),refitted=sum(refitted),sampling_ok=sampling_ok,
      optimization_ok=optimization_ok,evaluated=length(results),
      verification=refresh)
    if(verbose)cat(sprintf('Syring-Martin: w=%.6g, bootstrap coverage=%.4f, refitted=%d/%d%s%s\n',
      w,value,sum(refitted),length(results),if(refresh)' (fresh verification)' else '',
      if(isFALSE(sampling_ok))' [sampling check failed]' else
        if(!optimization_ok)' [loss-minimization check failed]' else ''))
    list(w=w,value=value,pointwise=if(complete)colMeans(covered) else
      rep(NA_real_,nrow(X_eval)),
      per_bootstrap=c(per_bootstrap,rep(NA_real_,length(cache)-length(results))),
      sampling_ok=sampling_ok,optimization_ok=optimization_ok,
      failed_bootstrap=which(!status),evaluated=length(results),
      posterior_diagnostics=lapply(evaluated_cache,function(z)z$diagnostics))
  }
  w <- w_initial; best <- NULL; search_failure <- NULL
  for(iteration in seq_len(max_iter)) {
    trial <- evaluate(w)
    if(isFALSE(trial$sampling_ok) || !trial$optimization_ok) {
      search_failure <- list(w=w,sampling_ok=trial$sampling_ok,
        optimization_ok=trial$optimization_ok,failed_bootstrap=trial$failed_bootstrap,
        evaluated=trial$evaluated)
      if(is.null(best))best <- trial
      break
    }
    if(is.null(best) || abs(trial$value-target)<abs(best$value-target))best <- trial
    if(abs(trial$value-target)<=tol)break
    # Algorithm 1, equation (4): undercoverage decreases w, widening regions.
    w <- min(w_bounds[2],max(w_bounds[1],w+gain*iteration^(-power)*(trial$value-target)))
    if(identical(w,trial$w))break
  }
  verified <- verify && is.finite(best$value) && abs(best$value-target)<=tol
  if(verified)best <- evaluate(best$w,refresh=TRUE)
  list(w=best$w,method='syring_martin',numerator=NA_real_,mean_cv=NA_real_,
    target=target,criterion='average pointwise bootstrap coverage of credible intervals',
    value=best$value,criterion_met=is.finite(best$value) && abs(best$value-target)<=tol,
    converged=is.finite(best$value) && abs(best$value-target)<=tol &&
      !isFALSE(best$sampling_ok) && best$optimization_ok,
    sampling_ok=best$sampling_ok,optimization_ok=best$optimization_ok,
    search_failure=search_failure,
    history=do.call(rbind,history),
    pointwise=best$pointwise,per_bootstrap=best$per_bootstrap,
    estimate=bootstrap$estimate,reference=reference,beta_reference=beta_reference,
    bootstrap=bootstrap,tolerance=tol,interval=interval,
    posterior_diagnostics=best$posterior_diagnostics,
    settings=list(alpha=alpha,w_bounds=w_bounds,gain=gain,power=power,
      reuse_draws=reuse_draws,verified=verified,workers=workers,
      reestimated_loss=isTRUE(bootstrap$reestimated_loss)))
}
