# Smallest common symmetric width covering at least p of the test responses.
# Type 1 selects the ceiling(n*p)-th absolute error, with no interpolation.
POINT_WIDTH_PROBS <- c(.10,.25,.50,.90,.95)

symmetric_test_widths <- function(response,prediction,probs=POINT_WIDTH_PROBS) {
  stopifnot(length(response)==length(prediction),all(probs>0 & probs<=1))
  widths <- if(anyNA(prediction))rep(NA_real_,length(probs)) else
    2*quantile(abs(response-prediction),probs=probs,type=1,names=FALSE)
  setNames(widths,paste0('symmetric_width_',100*probs))
}

# Older saved results keep the point predictions as predictive-CDF locations.
# These locations are identical for the fixed and adaptive residual KDEs.
saved_point_predictions <- function(object,model) {
  individual <- object$ind_scores
  if(!is.null(individual) && 'prediction'%in%names(individual)) {
    x <- individual[individual$model==model,]
    return(list(response=x$response,prediction=x$prediction))
  }
  grids <- object$predictive_CDF[[model]]
  if(!length(grids))return(NULL)
  list(response=grids[[1L]]$response,prediction=grids[[1L]]$location)
}

add_symmetric_width_scores <- function(object,probs=POINT_WIDTH_PROBS) {
  metrics <- paste0('symmetric_width_',100*probs)
  for(metric in metrics)if(!metric%in%names(object$scores))object$scores[[metric]] <- NA_real_
  for(model in object$scores$model) {
    point <- saved_point_predictions(object,model)
    if(is.null(point))next
    object$scores[object$scores$model==model,metrics] <-
      symmetric_test_widths(point$response,point$prediction,probs)
  }
  object$point_width_probs <- probs
  object
}
