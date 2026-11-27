#' Harmony integration with e-means and soft EMA
#'
#' An independent package derived from the frozen Harmony/e-means research
#' fork. See RunHarmony and harmony_options for the public interfaces.
#'
#' @useDynLib harmonyEMA, .registration = TRUE
#' @importFrom Rcpp loadModule
#' @importFrom methods new as is hasArg
#' @importFrom cowplot plot_grid
#' @importFrom rlang .data %||%
#' @importFrom stats model.matrix
#' @name harmonyEMA
#' @docType package
"_PACKAGE"

loadModule("harmonyEMA_module", TRUE)
