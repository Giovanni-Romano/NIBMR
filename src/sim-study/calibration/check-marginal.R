# Verify the integrated Gaussian/IG prior and the Stan target/gradient.
# Run from R/; no long sampling runs or simulation-study artifacts are needed.
source('src/01a-utils.R')
for(d in c(1L,8L))for(norm in c(.001,.1,1,5)) {
  a <- 1; b <- .005; ss <- norm^2
  log_density <- a*log(b)+lgamma(a+d/2)-lgamma(a)-
    d/2*log(2*pi)-(a+d/2)*log(b+ss/2)
  ratio <- integrate(function(log_v) {
    v <- exp(log_v)
    exp(-d/2*log(2*pi*v)-ss/(2*v)+a*log(b)-lgamma(a)-
      (a+1)*log_v-b/v+log_v-log_density)
  },-30,30,rel.tol=1e-9)$value
  stopifnot(abs(ratio-1)<1e-7)
}
set.seed(28)
X <- cbind(1,matrix(rnorm(40),10,4))
dat <- list(n=10L,P=5L,X=X,y=rnorm(10),k=c(.8,1.2),c=.001,w=3,
  n_tau=3L,n_ig=3L,tau_idx=c(1L,2L,3L,3L),a_tau=c(1,1,2),
  b_tau=rep(.005,3),s=0L,intercept_mean=0,intercept_sd=100)
model <- rstan::stan_model(file='src/sim-study/calibration/nils-marginal.stan',auto_write=TRUE)
beta <- c(.1,-.2,.3,-.1,.2)
fit <- rstan::sampling(model,data=dat,chains=1,iter=1,warmup=0,
  algorithm='Fixed_param',init=list(list(beta=beta)),refresh=0)
r_target <- function(b) {
  value <- dnorm(b[1],dat$intercept_mean,dat$intercept_sd,log=TRUE)-
    dat$w*sum(loss_asymm(dat$y-drop(dat$X%*%b),dat$k,dat$c))
  for(j in seq_len(dat$n_ig)) {
    block <- b[1L+which(dat$tau_idx==j)]
    value <- value-(dat$a_tau[j]+length(block)/2)*log(dat$b_tau[j]+sum(block^2)/2)
  }
  value
}
lp <- function(b)rstan::log_prob(fit,b,adjust_transform=FALSE)
other <- beta+.03
stopifnot(abs((lp(other)-lp(beta))-(r_target(other)-r_target(beta)))<1e-8)
fd <- vapply(seq_along(beta),function(j) {
  left <- right <- beta; left[j] <- left[j]-1e-6; right[j] <- right[j]+1e-6
  (r_target(right)-r_target(left))/2e-6
},numeric(1))
stopifnot(max(abs(fd-rstan::grad_log_prob(fit,beta,adjust_transform=FALSE)))<1e-5)
cat('Passed: Gaussian/IG integration, Stan integrated target, and finite-difference gradient.\n')
