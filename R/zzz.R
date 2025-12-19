#' @import ggplot2
#' @import microbenchmark 
#' @importFrom stats dnbinom dpois quantile
#' @useDynLib SA24204189, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

utils::globalVariables(c("Count", "Observed", "Fitted"))
