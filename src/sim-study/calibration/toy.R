# Run from R/. A small experiment, separate from every saved pilot.
source('src/sim-study/spline-pilot/run.R')
source('src/01a-utils.R')
source('src/01b-mcmc.R')

prepare_calibration_toy <- function(
    pilot='sim-study/runs/spline-pilot-20261126-x1-x2',replicate=1L,grid_N=50L) {
  scores <- read.csv('sim-study/runs/bocconi-m5-validation/scores.csv')
  scores <- scores[scores$n==250 & scores$basis=='tp' & scores$k==10,]
  coverage <- aggregate(scores$f_full_CI_quant_coverage,
    scores[c('dgp','predictor')],mean)
  names(coverage)[3] <- 'coverage'
  selected <- coverage[which.min(coverage$coverage),]
  manifest <- readRDS(file.path(pilot,'manifest.rds'))
  worker <- spline_pilot_worker(manifest$settings)
  dataset <- sprintf('n250_%s_%s_r%03d',selected$dgp,selected$predictor,replicate)
  sim <- readRDS(file.path(pilot,'data',paste0(dataset,'.rds')))
  reference <- worker$make_design_M0(sim$dat,sim$predictor,splines=FALSE)
  design <- worker$make_pilot_design(sim$dat,sim$predictor,'tp',10L,reference)
  prepared <- worker$prepare_sim_nils_stan(worker,sim$dat,sim$predictor,'M0',
    w=1,design=design)
  grid <- expand.grid(x1=seq(-.5,.5,length.out=grid_N),
    x2=seq(-.5,.5,length.out=grid_N))
  X_eval <- worker$newdata_design(list(scenario=sim,designs=list(m5=design)),'m5',grid)
  list(worker=worker,scenario=sim,prepared=prepared,grid=grid,X_eval=X_eval,
    selection=coverage[order(coverage$coverage),],pilot=pilot,dataset=dataset)
}

make_calibration_sampler <- function(prepared,model,iter=3000L,warmup=1000L,
    chains=2L,cores=2L,output=NULL,marginal=FALSE,initial_beta=NULL) {
  function(X,y,freq,w,k=prepared$data$k,c=prepared$data$c,refresh=FALSE) {
    stopifnot(all(freq==1)) # This toy uses ordinary iid pairs, not survey weights.
    data <- prepared$data
    data$n <- nrow(X); data$X <- X; data$y <- y; data$w <- w
    data$k <- as.numeric(k); data$c <- c
    automatic <- is.list(model)
    if(automatic)marginal <- w>1
    active_model <- if(automatic)model[[if(marginal)'marginal' else 'noncentered']] else model
    if(!is.null(output)) {
      dir.create(output,recursive=TRUE,showWarnings=FALSE)
      signature <- list(data,iter,warmup,chains,marginal,active_model@model_code)
      if(w<.3)signature$wide_intercept <- TRUE
      if(refresh)signature$verification <- TRUE
      key <- digest::digest(signature)
      destination <- file.path(output,paste0('posterior-',key,'.rds'))
      cached <- if(file.exists(destination))readRDS(destination) else NULL
      if(!is.null(cached) && (isTRUE(cached$sampling_ok) || !automatic))return(cached)
      if(automatic) {
        # Both backends have the same coefficient posterior. A healthy cached
        # fit from the other backend is valid; failed fits are not recycled.
        other <- signature
        other[[5L]] <- !marginal
        other[[6L]] <- model[[if(marginal)'noncentered' else 'marginal']]@model_code
        for(budget in c(iter,warmup+8L*(iter-warmup))) {
          other[[2L]] <- budget
          alternative <- file.path(output,paste0('posterior-',digest::digest(other),'.rds'))
          if(file.exists(alternative)) {
            fit <- readRDS(alternative)
            if(isTRUE(fit$sampling_ok))return(fit)
          }
        }
      }
      if(!is.null(cached))return(cached)
    }
    sampled <- NULL
    for(attempt in 1:3) {
      initial <- lapply(seq_len(chains),function(chain) {
        wide <- w<.3 && chain>floor(chains/2)
        intercept <- if(wide)(-1)^chain*data$intercept_sd else rnorm(1,0,.1)
        if(marginal) {
          linear <- numeric(data$P)
          linear[1:3] <- lm.fit(X[,1:3,drop=FALSE],y)$coefficients
          beta <- if(chain%%2L==0L || is.null(initial_beta))linear else initial_beta
          if(wide)beta[1L] <- intercept
          return(list(beta=beta+rnorm(data$P,0,.005)))
        }
        tau2 <- exp(runif(data$n_tau,log(.005),log(2)))
        list(beta_intercept=intercept,z=rnorm(data$P-1L),tau2=tau2)
      })
      iterations <- warmup+(iter-warmup)*2L^(attempt-1L)
      fit <- rstan::sampling(active_model,data=data,iter=iterations,warmup=warmup,
        chains=chains,cores=min(chains,cores),thin=1L,init=initial,refresh=0,
        control=list(adapt_delta=.95,max_treedepth=12L,
          metric=if(marginal)'dense_e' else 'diag_e'))
      raw <- rstan::extract(fit,permuted=FALSE,inc_warmup=FALSE)
      parameters <- data.frame(posterior::summarise_draws(posterior::as_draws_array(raw),
        'rhat','ess_bulk','ess_tail'))
      selected <- !grepl('^tau2\\[',parameters$variable)
      p <- parameters[selected,]
      sp <- rstan::get_sampler_params(fit,inc_warmup=FALSE)
      sampler <- stan_diagnostics(sp,max_treedepth=12L)
      diagnostics <- data.frame(chains=chains,draws=dim(raw)[1]*chains,
        max_rhat=max(p$rhat),min_bulk_ess=min(p$ess_bulk),min_tail_ess=min(p$ess_tail),
        divergences=sum(sampler$divergences),treedepth_hits=sum(sampler$treedepth_hits),
        min_ebfmi=min(sampler$ebfmi))
      ok <- all(is.finite(unlist(diagnostics))) && diagnostics$max_rhat<1.01 &&
        diagnostics$min_bulk_ess>=400 && diagnostics$min_tail_ess>=400 &&
        diagnostics$divergences==0 && diagnostics$treedepth_hits==0 && diagnostics$min_ebfmi>=.3
      beta <- matrix(raw[,,paste0('beta[',seq_len(data$P),']'),drop=FALSE],
        ncol=data$P,dimnames=list(NULL,prepared$coefficient_names))
      sampled <- list(draws=beta,sampling_ok=ok,diagnostics=diagnostics,
        parameters=parameters,sampler=sampler,chain=rep(seq_len(chains),each=dim(raw)[1]),
        loss=list(k=data$k,c=data$c),
        settings=list(iter=iterations,warmup=warmup,chains=chains,w=w,
          parameterization=if(marginal)'marginal' else 'noncentered',verification=refresh))
      if(ok)break
    }
    if(!is.null(output)) {
      temporary <- paste0(destination,'.tmp')
      saveRDS(sampled,temporary)
      file.rename(temporary,destination)
    }
    sampled
  }
}

calibration_toy_intervals <- function(fit,X_eval) {
  list(hpd=nils_predictor_intervals(fit$draws,X_eval,.95,interval='hpd'),
    quantile=nils_predictor_intervals(fit$draws,X_eval,.95,interval='quantile'),
    mean=drop(X_eval%*%colMeans(fit$draws)))
}

# Diagnostic oracle only: never supplied to either calibration procedure.
calibration_D4_loss_shift <- function(k,c) {
  risk <- function(shift)integrate(function(error)
    loss_asymm(error-shift,k,c)*dgamma(error+.5,shape=5,rate=sqrt(5)),
    lower=-.5,upper=Inf,rel.tol=1e-8)$value
  optimize(risk,c(-.5,5),tol=1e-7)$minimum
}

run_calibration_toy <- function(B=100L,validation_replicates=2:10,grid_N=50L,
    calibration_iter=3000L,calibration_warmup=1000L,
    final_iter=6000L,final_warmup=1000L,seed=28112026L,
    output='sim-study/runs/calibration-toy-20261128-final',workers=4L,
    w_bounds=c(.02,50),reestimate_loss=FALSE,optim_starts=100L,
    full_optim_starts=1000L,parameterization=c('auto','marginal','noncentered'),
    calibration_chains=4L) {
  parameterization <- match.arg(parameterization)
  marginal <- parameterization!='noncentered'
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  setup <- prepare_calibration_toy(grid_N=grid_N)
  e <- setup$worker; sim <- setup$scenario; prepared <- setup$prepared
  write.csv(setup$selection,file.path(output,'scenario-selection.csv'),row.names=FALSE)
  settings <- list(dataset=setup$dataset,B=B,grid_N=grid_N,
    validation_replicates=validation_replicates,calibration_iter=calibration_iter,
    calibration_warmup=calibration_warmup,final_iter=final_iter,final_warmup=final_warmup,
    seed=seed,basis='tp',k=10L,selection=setup$selection,workers=workers,w_bounds=w_bounds,
    reestimate_loss=reestimate_loss,optim_starts=optim_starts,
    full_optim_starts=full_optim_starts,parameterization=parameterization,
    calibration_chains=calibration_chains)
  settings_path <- file.path(output,'settings.rds')
  if(file.exists(settings_path))stopifnot(identical(settings,readRDS(settings_path)))
  saveRDS(settings,settings_path)
  model_files <- c(noncentered='src/sim-study/stan/nils-gbi-noncentered.stan',
    marginal='src/sim-study/calibration/nils-marginal.stan')
  model <- if(parameterization=='auto')lapply(model_files,function(f)
    rstan::stan_model(file=f,auto_write=TRUE)) else
      rstan::stan_model(file=model_files[[parameterization]],auto_write=TRUE)
  # One seed at the start. Resamples are generated once, not per candidate w.
  set.seed(seed,kind=if(workers>1L)'L\'Ecuyer-CMRG' else RNGkind()[1])
  beta0 <- e$nils_setup(prepared$data$X,sim$dat$y)$start
  common <- list(X=prepared$data$X,y=sim$dat$y,beta0=unname(beta0),
    k=prepared$data$k,c=prepared$data$c)
  uilc <- do.call(calibrate_nils,c(common,list(method='uilc',K_fold=10L,
    optim_warn=FALSE)))
  bootstrap_path <- file.path(output,'bootstrap.rds')
  bootstrap <- if(file.exists(bootstrap_path))readRDS(bootstrap_path) else {
    b <- do.call(nils_calibration_bootstrap,c(common,list(B=B,
      loss_setup=if(reestimate_loss)e$nils_setup else NULL,
      optim_starts=optim_starts,full_optim_starts=full_optim_starts)))
    saveRDS(b,bootstrap_path); b
  }
  stopifnot(ncol(bootstrap$indices)==B,isTRUE(bootstrap$reestimated_loss)==reestimate_loss,
    identical(bootstrap$optim_starts,optim_starts),
    identical(bootstrap$full_optim_starts,full_optim_starts))
  posterior_sampler <- make_calibration_sampler(prepared,model,
    iter=calibration_iter,warmup=calibration_warmup,chains=calibration_chains,
    output=file.path(output,'calibration-posteriors'),marginal=marginal,
    initial_beta=bootstrap$estimate)
  calibration_args <- c(common,list(posterior_sampler=posterior_sampler,
    X_eval=setup$X_eval,bootstrap=bootstrap,w_initial=uilc$w,
    w_bounds=w_bounds,tol=.02,reuse_draws=TRUE,verify=TRUE,verbose=TRUE))
  calibrations <- list(uilc=uilc)
  for(method in c('bissiri','syring_martin')) {
    path <- file.path(output,paste0('calibration-',method,'.rds'))
    if(file.exists(path))calibrations[[method]] <- readRDS(path) else {
      args <- calibration_args
      if(method=='syring_martin') {
        # Algorithm 1 permits any initial guess. UILC avoids starting at the
        # larger Bissiri weight, whose posterior is harder to sample here.
        args$w_initial <- uilc$w
        args$gain <- 1
        args$workers <- workers
        args$posterior_sampler <- make_calibration_sampler(prepared,model,
          iter=calibration_iter,warmup=calibration_warmup,cores=1L,chains=calibration_chains,
          output=file.path(output,'calibration-posteriors'),marginal=marginal,
          initial_beta=bootstrap$estimate)
      }
      calibrations[[method]] <- do.call(calibrate_nils,c(args,list(method=method)))
      if(method=='bissiri' && calibrations[[method]]$criterion_met &&
         isFALSE(calibrations[[method]]$sampling_ok)) {
        # Refine a candidate whose criterion passed but independent MCMC did
        # not. This changes the numerical budget, never the prior or bootstrap.
        previous <- calibrations[[method]]
        refined_iter <- calibration_warmup+8L*(calibration_iter-calibration_warmup)
        args$w_initial <- previous$w
        args$posterior_sampler <- make_calibration_sampler(prepared,model,
          iter=refined_iter,warmup=calibration_warmup,chains=calibration_chains,
          output=file.path(output,'calibration-posteriors'),marginal=marginal,
          initial_beta=bootstrap$estimate)
        calibrations[[method]] <- do.call(calibrate_nils,c(args,list(method=method)))
        calibrations[[method]]$history <- rbind(previous$history,calibrations[[method]]$history)
        calibrations[[method]]$settings$refinement <- list(iter=refined_iter,
          warmup=calibration_warmup,chains=calibration_chains)
      }
      saveRDS(calibrations[[method]],path)
    }
    write.csv(calibrations[[method]]$history,file.path(output,paste0(method,'-history.csv')),row.names=FALSE)
  }
  saveRDS(calibrations,file.path(output,'calibrations.rds'))
  # Reuse each single calibrated weight on independent, already saved datasets.
  rows <- list()
  for(replicate_id in c(sim$replicate,validation_replicates)) {
    key <- sprintf('n250_%s_%s_r%03d',sim$dgp,sim$predictor,replicate_id)
    current <- readRDS(file.path(setup$pilot,'data',paste0(key,'.rds')))
    reference <- e$make_design_M0(current$dat,current$predictor,FALSE)
    design <- e$make_pilot_design(current$dat,current$predictor,'tp',10L,reference)
    X_eval <- e$newdata_design(list(scenario=current,designs=list(m5=design)),'m5',setup$grid)
    truth <- e$f_true(current$predictor,setup$grid$x1,setup$grid$x2)$f
    # D4 is intentionally unchanged: errors have mode 4/sqrt(5)-0.5, not zero.
    mode_shift <- if(current$dgp=='D4')4/sqrt(5)-.5 else 0
    loss <- e$nils_setup(design$X,current$dat$y)
    nil_shift <- if(current$dgp=='D4')calibration_D4_loss_shift(loss$k,loss$c) else NA_real_
    for(method in names(calibrations)) {
      destination <- file.path(output,paste0(key,'-',method,'.rds'))
      if(file.exists(destination))fit <- readRDS(destination) else {
        p <- e$prepare_sim_nils_stan(e,current$dat,current$predictor,'M0',
          design=design,calibration=calibrations[[method]])
        sample <- make_calibration_sampler(p,model,iter=final_iter,warmup=final_warmup,
          chains=4L,cores=4L,marginal=marginal,initial_beta=bootstrap$estimate)
        fit <- sample(p$data$X,p$data$y,rep(1,nrow(p$data$X)),calibrations[[method]]$w)
        fit$intervals <- calibration_toy_intervals(fit,X_eval)
        saveRDS(fit,destination)
      }
      stopifnot(isTRUE(all.equal(fit$settings$w,calibrations[[method]]$w)))
      for(type in c('hpd','quantile'))for(target in c('structural_signal','conditional_mode','population_NIL')) {
        target_value <- truth+switch(target,structural_signal=0,
          conditional_mode=mode_shift,population_NIL=nil_shift)
        ci <- fit$intervals[[type]]
        rows[[length(rows)+1L]] <- data.frame(dataset=key,replicate=replicate_id,
          validation=replicate_id!=sim$replicate,method=method,w=calibrations[[method]]$w,
          interval=type,target=target,
          coverage=mean(ci[,1]<=target_value & target_value<=ci[,2]),
          width=mean(ci[,2]-ci[,1]),signal_RMSE=sqrt(mean((fit$intervals$mean-target_value)^2)),
          sampling_ok=fit$sampling_ok,parameterization=fit$settings$parameterization,fit$diagnostics)
      }
      cat('Completed final fit:',key,method,'\n')
      write.csv(do.call(rbind,rows),file.path(output,'evaluation.csv'),row.names=FALSE)
    }
  }
  cat('Toy experiment saved in',output,'\n')
  invisible(list(calibrations=calibrations,evaluation=do.call(rbind,rows),output=output))
}

if(sys.nframe()==0L)run_calibration_toy()
