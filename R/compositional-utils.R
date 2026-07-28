#' Centered log-ratio transformation
#'
#' Internal auxiliary function for compositional analyses.
#'
#' @param x A numeric vector containing strictly positive compositional values.
#'
#' @return A centered log-ratio transformed vector.
#'
#' @noRd
.clr <- function(x) {
  lx <- as.numeric(log(x))
  lx - mean(lx)
}
