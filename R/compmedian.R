#' Aitchison Compositional Median
#'
#' Computes the compositional median of a set of compositions according to
#' the Aitchison geometry.
#'
#' The input compositions are transformed to centered log-ratio coordinates.
#' The geometric median is then estimated in the transformed space using the
#' Weiszfeld algorithm. Finally, the resulting vector is transformed back to
#' the simplex and normalized to sum to one.
#'
#' Because the centered log-ratio transformation is undefined for zero
#' components, all values in `profmatrix` must be strictly positive. Zero
#' replacement, when required, must be performed before calling this function.
#'
#' @param profmatrix A numeric matrix containing strictly positive
#' compositional profiles. Each row represents a composition and each column
#' represents a component. Rows should sum to one.
#' @param tol A positive numeric value specifying the convergence tolerance
#' for the Weiszfeld algorithm. The default is `1e-10`.
#' @param maxit A positive integer specifying the maximum number of iterations.
#' The default is `1000`.
#'
#' @return A numeric vector representing the compositional median. Its
#' components sum to one, and its names correspond to the column names of
#' `profmatrix`, when available.
#'
#' @details
#' The Aitchison distance between two compositions is equivalent to the
#' Euclidean distance between their centered log-ratio coordinates.
#' Consequently, the compositional median can be obtained by calculating the
#' geometric median in centered log-ratio space.
#'
#' The geometric median is estimated iteratively using the Weiszfeld
#' algorithm. The component-wise median of the transformed profiles is used
#' as the initial solution.
#'
#' @examples
#' profiles <- matrix(
#'     c(0.20, 0.30, 0.50,
#'       0.25, 0.25, 0.50,
#'       0.30, 0.20, 0.50),
#'     nrow = 3,
#'     byrow = TRUE)
#'
#' colnames(profiles) <- c("AAA", "AAC", "AAG")
#'
#' compmedian(profiles)
#'
#' @importFrom matrixStats colMedians
#' @export
compmedian <- function(profmatrix, tol = 1e-10, maxit = 1000) {
  Y <- t(apply(profmatrix, 1, .clr))
  y <- matrixStats::colMedians(Y)

  for (i in seq_len(maxit)) {
    D <- sqrt(rowSums((Y - matrix(y, nrow(Y), ncol(Y), byrow = TRUE))^2))

    w <- 1 / pmax(D, 1e-12)
    y2 <- colSums(Y * w) / sum(w)

    #if (sqrt(sum((y2 - y)^2)) < tol) {
    #  break
    #}
    #y <- y2

    change <- sqrt(sum((y2 - y)^2))
    y <- y2

    if (change < tol) {
      break
    }
  }
  z <- exp(y)
  names(z) <- colnames(profmatrix)

  z / sum(z)
}
