# Numerical checks of the calibration equations; no long MCMC runs.
source('src/01a-utils.R')
source('src/01b-mcmc.R')
set.seed(28)
X <- cbind(1,matrix(runif(80),40,2)); y <- drop(X%*%c(.2,-.5,.8))+rnorm(40)
args <- list(X=X,y=y,beta0=c(0,0,0),k=c(1,1),c=.01,K_fold=4L,seed=28L)
a <- do.call(calibrate_nils_uilc,args); rng <- .Random.seed
b <- do.call(calibrate_nils,args)
stopifnot(identical(a,b),identical(rng,.Random.seed),a$numerator==.5)

# The weighted shortest interval must actually contain its requested mass.
x <- c(-3,-1,0,1,6); weights <- c(.01,.02,.92,.02,.03)
h <- nils_pointwise_intervals(matrix(x),.95,weights)
stopifnot(identical(as.numeric(h),c(-1,1)),
  sum(weights[x>=h[1] & x<=h[2]])>=.95,
  identical(nils_pointwise_intervals(matrix(1:100),.95),
    coda::HPDinterval(coda::as.mcmc(matrix(1:100)),prob=.95)))
small_draws <- matrix(seq(-1,1,length.out=1000),500L,2L)
evaluation <- cbind(1,seq(-1,1,length.out=205))
stopifnot(isTRUE(all.equal(unname(nils_predictor_intervals(small_draws,evaluation)),
  unname(nils_pointwise_intervals(small_draws%*%t(evaluation))),check.attributes=FALSE)))

# Exact one-dimensional NIL posterior on a fine quadrature grid. Deterministic
# inverse-CDF draws isolate calibration arithmetic from MCMC sampling errors.
grid <- seq(-15,15,length.out=20001L)
k <- c(.8,.8); cn <- .1; n <- 35L
yy <- rnorm(n,.6,.7); xx <- matrix(1,n,1)
exact <- function(X,y,freq,w,k_pair=k,c_value=cn) {
  residual <- outer(-grid,y,'+')
  loss <- matrix(loss_asymm(as.numeric(residual),k_pair,c_value),length(grid))%*%freq
  mass <- exp(-w*loss+dnorm(grid,0,3,log=TRUE)); mass <- drop(mass/sum(mass))
  list(grid=grid,mass=mass,loss=drop(loss))
}
sampler <- function(X,y,freq,w,k,c) {
  z <- exact(X,y,freq,w,k,c)
  index <- pmin(length(grid),findInterval((seq_len(6000)-.5)/6000,cumsum(z$mass))+1L)
  list(draws=matrix(grid[index]),sampling_ok=TRUE)
}
p <- nils_calibration_draws(xx,yy,rep(1,n),1,k,cn,sampler)
q <- nils_calibration_draws(xx,yy,rep(1,n),1.1,k,cn,sampler,
  cache=p$cache,reuse_draws=TRUE)
z <- exact(xx,yy,rep(1,n),1.1)
stopifnot(!q$refitted,
  abs(sum(q$weights[q$cache$draws[,1]>.5])-sum(z$mass[z$grid>.5]))<.003)
refreshed <- logical(0)
cached_sampler <- function(X,y,freq,w,k,c,refresh=FALSE) {
  refreshed <<- c(refreshed,refresh)
  sampler(X,y,freq,w,k,c)
}
invisible(nils_calibration_draws(xx,yy,rep(1,n),1,k,cn,cached_sampler))
invisible(nils_calibration_draws(xx,yy,rep(1,n),1,k,cn,cached_sampler,refresh=TRUE))
stopifnot(identical(refreshed,c(FALSE,TRUE)))

boot <- nils_calibration_bootstrap(xx,yy,.5,k,cn,B=60L)
stopifnot(identical(dim(boot$beta),c(60L,1L)))
common <- list(X=xx,y=yy,beta0=.5,k=k,c=cn,posterior_sampler=sampler,
  X_eval=matrix(c(1,2),2L,1L),point_weights=c(.25,.75),bootstrap=boot,
  alpha=.1,w_bounds=c(.02,20),w_initial=1,tol=.015,reuse_draws=TRUE)
bhw <- do.call(calibrate_nils,c(common,list(method='bissiri')))
stopifnot(bhw$converged,abs(bhw$value-.9)<=.015,
  isTRUE(all.equal(bhw$value,sum(c(.25,.75)*bhw$pointwise))))
for(g in 1:2) {
  scale <- g
  bounds <- 2*scale*boot$estimate-
    quantile(scale*boot$beta[,1],c(.95,.05),names=FALSE)
  stopifnot(max(abs(bounds-bhw$confidence_intervals[g,]))<1e-12)
}
sm <- do.call(calibrate_nils,c(common,list(method='syring_martin',
  gain=2,max_iter=3L,verify=FALSE)))
stopifnot(isTRUE(all.equal(sm$value,mean(sm$per_bootstrap))),
  isTRUE(all.equal(sm$value,sum(c(.25,.75)*sm$pointwise))))
if(nrow(sm$history)>1L)stopifnot(abs(sm$history$w[2]-
  (sm$history$w[1]+2*sm$history$difference[1]))<1e-12)
# A bounded, unsuccessful search must not be labelled calibrated.
failed <- do.call(calibrate_nils,c(modifyList(common,list(w_bounds=c(.001,.002),
  w_initial=.0015)),list(method='bissiri',verify=TRUE)))
stopifnot(!failed$converged,!failed$settings$verified)
bad_sampler <- function(X,y,freq,w,k,c) {
  z <- sampler(X,y,freq,w,k,c); z$sampling_ok <- FALSE; z
}
bad <- do.call(calibrate_nils_syring_martin,modifyList(common,list(
  posterior_sampler=bad_sampler,max_iter=3L,verify=FALSE)))
stopifnot(!bad$converged,nrow(bad$history)==1L,!is.null(bad$search_failure),
  bad$history$evaluated<ncol(boot$indices),is.na(bad$value),!bad$settings$verified)

# Two independently identified locations give different coverage indicators.
# Check against direct coda intervals, so joint coverage cannot accidentally
# replace the requested weighted average of pointwise coverage.
group <- rep(1:2,c(18,17)); X2 <- cbind(group==1,group==2)*1
y2 <- c(yy[1:18],3*yy[19:35]); N <- 4000L
sampler2 <- function(X,y,freq,w,k,c) {
  draws <- vapply(1:2,function(j) {
    used <- X[,j]==1
    z <- exact(matrix(1,sum(used),1),y[used],freq[used],w,k,c)
    index <- pmin(length(grid),findInterval((seq_len(N)-.5)/N,cumsum(z$mass))+1L)
    grid[index]
  },numeric(N))
  list(draws=draws,sampling_ok=TRUE)
}
boot2 <- nils_calibration_bootstrap(X2,y2,c(.5,1),k,cn,B=30L)
sm2 <- calibrate_nils_syring_martin(X2,y2,c(.5,1),k,cn,sampler2,
  X_eval=diag(2),point_weights=c(.25,.75),bootstrap=boot2,
  w_initial=3,alpha=.1,max_iter=1L,verify=FALSE)
covered <- t(vapply(seq_len(30),function(b) {
  i <- boot2$indices[,b]
  p <- sampler2(X2[i,],y2[i],rep(1,length(i)),3,k,cn)$draws
  ci <- coda::HPDinterval(coda::as.mcmc(p),prob=.9)
  ci[,1]<=boot2$estimate & boot2$estimate<=ci[,2]
},logical(2)))
stopifnot(abs(sm2$value-mean(drop(covered%*%c(.25,.75))))<1e-12,
  abs(sm2$value-mean(apply(covered,1,all)))>.01)
reestimated <- 0L
loss_setup <- function(X,y) {
  reestimated <<- reestimated+1L
  list(k=rep(.8+abs(mean(y))/10,2),c=.1)
}
varying <- nils_calibration_bootstrap(xx,yy,.5,k,cn,B=8L,loss_setup=loss_setup)
stopifnot(reestimated==8L,varying$reestimated_loss,
  length(unique(varying$bootstrap_loss$k[,1]))>1L)
used_loss <- list()
audit_sampler <- function(X,y,freq,w,k,c) {
  used_loss[[length(used_loss)+1L]] <<- list(k=k,c=c)
  sampler(X,y,freq,w,k,c)
}
vary <- calibrate_nils_syring_martin(xx,yy,.5,k,cn,audit_sampler,
  bootstrap=varying,w_initial=1,max_iter=1L,verify=FALSE)
stopifnot(vary$settings$reestimated_loss)
for(b in seq_len(8L)) {
  stopifnot(isTRUE(all.equal(unname(used_loss[[b]]$k),unname(varying$bootstrap_loss$k[b,]))),
    identical(used_loss[[b]]$c,varying$bootstrap_loss$c[b]))
  i <- varying$indices[,b]
  objective <- sum(loss_asymm(yy[i]-drop(xx[i,,drop=FALSE]%*%varying$beta[b,]),
    used_loss[[b]]$k,used_loss[[b]]$c))
  stopifnot(abs(objective-varying$optimization$bootstrap$value[b])<1e-8)
}
used_loss <- list()
invisible(calibrate_nils_bissiri(xx,yy,.5,k,cn,audit_sampler,
  bootstrap=varying,w_initial=1,tol=.99,verify=FALSE))
stopifnot(identical(used_loss[[1]]$k,k),identical(used_loss[[1]]$c,cn))
if(.Platform$OS.type!='windows') {
  parallel_result <- do.call(calibrate_nils_syring_martin,c(common,
    list(workers=2L,seed=29L,gain=2,max_iter=3L,verify=FALSE)))
  stopifnot(isTRUE(all.equal(sm$history$w,parallel_result$history$w)),
    isTRUE(all.equal(sm$history$value,parallel_result$history$value)))
  random_task <- function(i)list(cache=list(sampling_ok=TRUE),
    optimization_ok=TRUE,value=rnorm(1))
  two_updates <- function()unlist(lapply(1:2,function(i)vapply(
    nils_calibration_map(1:20,random_task,2L,stop_on_failure=TRUE),`[[`,numeric(1),'value')))
  set.seed(29,kind="L'Ecuyer-CMRG"); a <- two_updates()
  set.seed(29,kind="L'Ecuyer-CMRG"); b <- two_updates()
  stopifnot(identical(a,b),!anyDuplicated(a))
}
cat('Passed: UILC equality/RNG, weighted HPD mass, exact NIL reweighting,\n',
  'Bissiri interval/mass equation, Syring-Martin pointwise (not joint) coverage/update,\n',
  'fixed/re-estimated loss scales, fresh-verification requests, failure reporting,\n',
  'and parallel criterion/RNG checks (on systems supporting forks).\n')
