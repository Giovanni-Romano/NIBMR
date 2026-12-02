# Existing identifiers keep their meaning; suffixes denote comparison variants.
model_family <- function(model) sub("_.*$", "", tolower(model))
study_models <- function(settings = list()) {
  c(paste0("m", 0:5), if (isTRUE(settings$compare_splines)) c("m0_tp", "m1_dr", "m5_tp"))
}
model_colours <- function(models) {
  colours <- c(M0 = "#BC8500", M1 = "#009E73", M2 = "#0072B2", M3 = "#D55E00",
    M4 = "#CC79A7", M5 = "#4DAAC5", M0_TP = "#785C00", M1_DR = "#00643F", M5_TP = "#274D89")
  colours[toupper(models)]
}
