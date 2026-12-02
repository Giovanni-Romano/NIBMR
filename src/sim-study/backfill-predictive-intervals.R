# Run from R/: Rscript --vanilla src/sim-study/backfill-predictive-intervals.R
# Uses saved predictive CDFs; regression fits and existing result RDSs are untouched.
source('src/sim-study/spline-pilot/run.R')

backfill_predictive_intervals <- function(directory,level=.95,workers=4L) {
  files <- list.files(file.path(directory,'results'),pattern='[.]rds$',full.names=TRUE)
  output <- file.path(directory,'predictive-intervals',paste0('level-',format(level,trim=TRUE)))
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  evaluate <- function(file) {
    record <- readRDS(file)
    test <- add_predictive_interval_scores(add_crps_scores(record$test),level)
    old <- setdiff(names(record$test$scores),grep('^PI_',names(record$test$scores),value=TRUE))
    stopifnot(identical(record$test$scores[old],test$scores[old]))
    saveRDS(list(scenario=record$scenario,specification=record$specification,
      predictive_interval_level=level,predictive_intervals=test$predictive_intervals,
      scores=test$scores[c('model',grep('^PI_',names(test$scores),value=TRUE))]),
      file.path(output,basename(file)))
    csv <- sub('[.]rds$','.csv',file)
    x <- read.csv(csv)
    model <- if('model_family'%in%names(x))x$model_family else x$model
    i <- match(model,test$scores$model)
    stopifnot(!anyNA(i))
    columns <- c(intersect(c('CRPS','CRPS_ssvkernel'),names(test$scores)),
      grep('^PI_',names(test$scores),value=TRUE))
    for(metric in columns) x[[metric]] <- test$scores[[metric]][i]
    spline_write_csv(x,csv)
    rows <- list()
    for(model in names(test$predictive_intervals))for(method in names(test$predictive_intervals[[model]])) {
      sets <- test$predictive_intervals[[model]][[method]]
      stopifnot(all(sets$hpd$width<=sets$quant$width+1e-10))
      for(type in names(sets)) {
        interval <- sets[[type]]
        rows[[length(rows)+1L]] <- cbind(as.data.frame(record$scenario[c('n','dgp','predictor','replicate')]),
          file=basename(file),model=model,kde_method=method,interval=type,level=level,
          n_test=nrow(interval),n_covered=sum(interval$covered),coverage=mean(interval$covered),
          mean_width=mean(interval$width))
      }
    }
    do.call(rbind,rows)
  }
  rows <- if(workers>1L)parallel::mclapply(files,evaluate,mc.cores=workers,
    mc.preschedule=FALSE,mc.set.seed=FALSE) else lapply(files,evaluate)
  stopifnot(all(vapply(rows,is.data.frame,logical(1))))
  summary <- do.call(rbind,rows)
  write.csv(summary,file.path(output,'coverage.csv'),row.names=FALSE)
  collect_spline_pilot(directory)
  cat(directory,':',nrow(summary),'model/method/interval records at level',level,'\n')
  invisible(summary)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  level <- if(length(args))as.numeric(args[1L])else .95
  workers <- if(length(args)>1L)as.integer(args[2L])else 4L
  directories <- if(length(args)>2L)args[-c(1L,2L)] else file.path('sim-study/runs',
    c('spline-pilot-20261126-x1-x2','spline-pilot-20261126','bocconi-m5-validation'))
  for(directory in directories)backfill_predictive_intervals(directory,level,workers)
}
