# Run from R/. Reuses one saved pilot dataset and its original posterior inputs.
source("src/sim-study/spline-pilot/run.R")

prepare_m5_comparison <- function(dataset = "n250_D4_X2_r006", basis = "tp", k = 10L,
  pilot = "sim-study/runs/spline-pilot-20261126-x1-x2",
  methods = c("centered", "noncentered")) {
  methods <- match.arg(methods, c("centered", "noncentered"), several.ok = TRUE)
  manifest <- readRDS(file.path(pilot, "manifest.rds"))
  e <- spline_pilot_worker(manifest$settings, file.path(pilot, "stan-model.rds"))
  sim <- readRDS(file.path(pilot, "data", paste0(dataset, ".rds")))
  saved <- readRDS(file.path(pilot, "results", paste0(dataset, "_", basis, "_k", k, ".rds")))
  reference <- e$make_design_M0(sim$dat, sim$predictor, splines = FALSE)
  design <- e$make_pilot_design(sim$dat, sim$predictor, basis, k, reference)
  prepared <- e$prepare_sim_nils_stan(e, sim$dat, sim$predictor, "M0",
    design = design, reference_fit = saved$model_summaries$m0$metadata)
  models <- list()
  if ("centered" %in% methods) models$centered <- e$compile_nils_stan()
  if ("noncentered" %in% methods) models$noncentered <- rstan::stan_model(
    file = "src/sim-study/stan/nils-gbi-noncentered.stan", auto_write = TRUE)
  list(data = prepared$data, coefficient_names = prepared$coefficient_names,
    tau_names = prepared$tau_names, dataset = dataset, basis = basis, k = k,
    control = saved$model_summaries$m5$metadata$stan_settings$control,
    original_diagnostics = saved$model_summaries$m5$sampler, models = models)
}

compare_m5_parameterizations <- function(setup, iter = 6000L, warmup = 3000L,
  chains = 4L, cores = 4L, seed = 27112026L,
  output = file.path("sim-study/runs/m5-parameterization",
    paste0(setup$dataset, "_", setup$basis, "_k", setup$k)),
  trace_pars = c("beta", "tau", "log_loss_kernel"), retain_thin = 1L) {
  stopifnot(iter > warmup, retain_thin >= 1L, retain_thin == as.integer(retain_thin))
  dat <- setup$data
  set.seed(seed)
  # Dispersed starts, identical in actual beta/tau2 coordinates across methods.
  initial <- replicate(chains, {
    tau2 <- exp(runif(dat$n_tau, log(.005), log(2)))
    list(beta = c(rnorm(1, 0, .1), rnorm(dat$P - 1L, 0, sqrt(tau2)[dat$tau_idx])),
      tau2 = tau2)
  }, simplify = FALSE)
  initial_nc <- lapply(initial, function(x) list(beta_intercept = x$beta[1],
    z = x$beta[-1] / sqrt(x$tau2)[dat$tau_idx], tau2 = x$tau2))
  inits <- list(centered = initial, noncentered = initial_nc)[names(setup$models)]
  fits <- summaries <- summaries_full <- retained_draws <- sampler <- traces <- list()
  elapsed <- setNames(numeric(length(setup$models)), names(setup$models))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(setup = setup[setdiff(names(setup), "models")], initial = inits,
    settings = list(iter = iter, warmup = warmup, chains = chains, seed = seed,
      trace_pars = trace_pars, retain_thin = retain_thin, stan_thin = 1L)),
    file.path(output, "inputs.rds"))
  for (method in names(setup$models)) {
    start <- proc.time()[["elapsed"]]
    fit <- rstan::sampling(setup$models[[method]], data = dat,
      chains = chains, cores = min(cores, chains), iter = iter, warmup = warmup,
      thin = 1L, init = inits[[method]], seed = seed, control = setup$control,
      refresh = max(1L, floor(iter / 10L)))
    elapsed[method] <- proc.time()[["elapsed"]] - start
    fits[[method]] <- fit
    saveRDS(fit, file.path(output, paste0(method, "-fit.rds")))
    # Include physical coefficients/scales, sampling coordinates (z), and lp__.
    draws_full <- posterior::as_draws_array(rstan::extract(fit, permuted = FALSE))
    keep <- seq.int(1L, dim(draws_full)[1L], by = retain_thin)
    retained_draws[[method]] <- posterior::as_draws_array(draws_full[keep, , , drop = FALSE])
    saveRDS(list(draws = retained_draws[[method]], iteration = warmup + keep),
      file.path(output, paste0(method, "-retained-draws.rds")))
    summarize <- function(draws) data.frame(method = method,
      posterior::summarise_draws(draws, "rhat", "ess_bulk", "ess_tail",
        median = median, q025 = function(x) unname(quantile(x, .025)),
        q975 = function(x) unname(quantile(x, .975))))
    summaries_full[[method]] <- summarize(draws_full)
    summaries[[method]] <- if(retain_thin == 1L)summaries_full[[method]] else
      summarize(retained_draws[[method]])
    sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
    sampler[[method]] <- data.frame(method = method,
      stan_diagnostics(sp, setup$control$max_treedepth))
    tau_x2 <- match("x2.nonlinear", setup$tau_names)
    beta_x2 <- 1L + which(dat$tau_idx == tau_x2)
    traces[[method]] <- rstan::traceplot(fit, pars = trace_pars,
      inc_warmup = FALSE, ncol = 2)
    n_panels <- dim(rstan::extract(fit, pars = trace_pars, permuted = FALSE))[3L]
    grDevices::pdf(file.path(output, paste0(method, "-trace.pdf")), width = 11,
      height = max(7, 1.6 * ceiling(n_panels / 2)))
    print(traces[[method]])
    grDevices::dev.off()
    # Locate divergences in the same physical coefficient/scale coordinates.
    raw <- rstan::extract(fit, pars = c("beta", "tau"), permuted = FALSE)
    divergent <- unlist(lapply(sp, function(x) x[, "divergent__"] == 1))
    x <- as.vector(raw[, , paste0("tau[", tau_x2, "]")])
    y <- as.vector(raw[, , paste0("beta[", beta_x2[1L], "]")])
    grDevices::pdf(file.path(output, paste0(method, "-pairs.pdf")), width = 7, height = 6)
    plot(x, y, pch = 16, cex = .3, col = grDevices::adjustcolor("black", .15),
      xlab = "x2 nonlinear SD", ylab = paste0("beta[", beta_x2[1L], "]"), main = method)
    points(x[divergent], y[divergent], pch = 16, cex = .5, col = "red")
    grDevices::dev.off()
  }
  parameters <- do.call(rbind, summaries)
  parameters$bulk_ess_per_second <- parameters$ess_bulk / elapsed[parameters$method]
  parameters_full <- do.call(rbind, summaries_full)
  parameters_full$bulk_ess_per_second <- parameters_full$ess_bulk / elapsed[parameters_full$method]
  sampler <- do.call(rbind, sampler)
  comparison <- do.call(rbind, lapply(names(fits), function(method) {
    p <- parameters_full[parameters_full$method == method, ]
    retained <- parameters[parameters$method == method, ]
    # tau2 duplicates tau for these convergence summaries.
    p <- p[!grepl("^tau2\\[", p$variable), ]
    retained <- retained[!grepl("^tau2\\[", retained$variable), ]
    s <- sampler[sampler$method == method, ]
    data.frame(method = method, seconds = elapsed[method],
      draws_full = chains * (iter - warmup),
      draws_retained = chains * dim(retained_draws[[method]])[1L],
      max_rhat = max(p$rhat), min_bulk_ess = min(p$ess_bulk), min_tail_ess = min(p$ess_tail),
      min_bulk_ess_per_second = min(p$bulk_ess_per_second),
      retained_max_rhat = max(retained$rhat), retained_min_bulk_ess = min(retained$ess_bulk),
      retained_min_tail_ess = min(retained$ess_tail),
      min_ebfmi = min(s$ebfmi), divergences = sum(s$divergences),
      treedepth_hits = sum(s$treedepth_hits))
  }))
  write.csv(parameters, file.path(output, "parameters.csv"), row.names = FALSE)
  write.csv(parameters_full, file.path(output, "parameters-full.csv"), row.names = FALSE)
  write.csv(sampler, file.path(output, "sampler-by-chain.csv"), row.names = FALSE)
  write.csv(comparison, file.path(output, "comparison.csv"), row.names = FALSE)
  print(comparison, row.names = FALSE)
  invisible(list(fits = fits, draws = retained_draws, comparison = comparison,
    parameters = parameters, parameters_full = parameters_full,
    sampler = sampler, traces = traces, output = output))
}

# Noncentered-only sampling comparison across bases on one saved dataset.
# Per chain: 1,000 warmup + 5,000 post-warmup; retain 500 draws.
# Full chains remain available for diagnostics, including consecutive energies.
compare_m5_noncentered_bases <- function(dataset = "n250_D4_X2_r006", k = 20L,
  bases = c("tp", "ps_dr", "ps_mmr"), iter = 6000L, warmup = 1000L,
  chains = 4L, cores = 4L, seed = 27112026L,
  pilot = "sim-study/runs/spline-pilot-20261126-x1-x2",
  output = file.path("sim-study/runs/m5-noncentered-bases", paste0(dataset, "_k", k,
    "_warmup", warmup, "_post", iter - warmup, "_thin", retain_thin)),
  trace_pars = c("beta", "tau", "log_loss_kernel"), retain_thin = 10L) {
  runs <- setNames(vector("list", length(bases)), bases)
  for (basis in bases) {
    message("Noncentered M5: ", basis, ", k = ", k)
    # Preserve each specification's original pilot loss, learning rate and priors.
    setup <- prepare_m5_comparison(dataset, basis, k, pilot, methods = "noncentered")
    runs[[basis]] <- compare_m5_parameterizations(setup,
      iter = iter, warmup = warmup, chains = chains, cores = cores, seed = seed,
      output = file.path(output, basis), trace_pars = trace_pars, retain_thin = retain_thin)
  }
  combine <- function(name) do.call(rbind, lapply(bases, function(basis)
    data.frame(dataset = dataset, basis = basis, k = k, runs[[basis]][[name]], row.names = NULL)))
  comparison <- combine("comparison")
  parameters <- combine("parameters")
  parameters_full <- combine("parameters_full")
  sampler <- combine("sampler")
  write.csv(comparison, file.path(output, "comparison.csv"), row.names = FALSE)
  write.csv(parameters, file.path(output, "parameters.csv"), row.names = FALSE)
  write.csv(parameters_full, file.path(output, "parameters-full.csv"), row.names = FALSE)
  write.csv(sampler, file.path(output, "sampler-by-chain.csv"), row.names = FALSE)
  print(comparison, row.names = FALSE)
  invisible(list(comparison = comparison, parameters = parameters,
    parameters_full = parameters_full, sampler = sampler,
    fits = lapply(runs, function(x) x$fits$noncentered),
    draws = lapply(runs, function(x) x$draws$noncentered),
    traces = lapply(runs, function(x) x$traces$noncentered), output = output))
}
