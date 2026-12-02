# Run from R/: Rscript --vanilla src/sim-study/backfill-point-widths.R
# Reuses saved point predictions; fitted-result RDS files are unchanged.
source('src/sim-study/spline-pilot/run.R')

backfill_point_widths <- function(directory,workers=4L) {
  files <- list.files(file.path(directory,'results'),pattern='[.]rds$',full.names=TRUE)
  output <- file.path(directory,'point-prediction-widths')
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  evaluate <- function(file) {
    record <- readRDS(file)
    test <- add_symmetric_width_scores(record$test)
    csv <- sub('[.]rds$','.csv',file)
    x <- read.csv(csv)
    model <- if('model_family'%in%names(x))x$model_family else x$model
    i <- match(model,test$scores$model)
    stopifnot(!anyNA(i))
    metrics <- grep('^symmetric_width_',names(test$scores),value=TRUE)
    for(metric in metrics)x[[metric]] <- test$scores[[metric]][i]
    rows <- list()
    for(model in test$scores$model) {
      point <- saved_point_predictions(test,model)
      if(is.null(point))next
      error <- abs(point$response-point$prediction)
      row <- test$scores[test$scores$model==model,]
      stopifnot(all(is.finite(error)),
        abs(sqrt(mean(error^2))-row$RMSE)<1e-10,
        abs(mean(error)-row$MAE)<1e-10)
      for(j in seq_along(POINT_WIDTH_PROBS)) {
        p <- POINT_WIDTH_PROBS[j]; radius <- row[[metrics[j]]]/2
        covered <- sum(error<=radius); below <- sum(error<radius)
        stopifnot(covered>=ceiling(length(error)*p),below<ceiling(length(error)*p))
        rows[[length(rows)+1L]] <- cbind(as.data.frame(record$scenario[c('n','dgp','predictor','replicate')]),
          file=basename(file),model=model,fraction=p,n_test=length(error),
          radius=radius,width=2*radius,n_covered=covered,empirical_fraction=covered/length(error))
      }
    }
    spline_write_csv(x,csv)
    do.call(rbind,rows)
  }
  rows <- if(workers>1L)parallel::mclapply(files,evaluate,mc.cores=workers,
    mc.preschedule=FALSE,mc.set.seed=FALSE) else lapply(files,evaluate)
  stopifnot(all(vapply(rows,is.data.frame,logical(1))))
  widths <- do.call(rbind,rows)
  write.csv(widths,file.path(output,'widths.csv'),row.names=FALSE)
  collect_spline_pilot(directory)
  cat(directory,':',nrow(widths),'symmetric widths from saved point predictions.\n')
  invisible(widths)
}

if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  directories <- if(length(args))args else file.path('sim-study/runs',
    c('spline-pilot-20261126-x1-x2','spline-pilot-20261126','bocconi-m5-validation'))
  for(directory in directories)backfill_point_widths(directory)
}
