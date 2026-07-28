#' Aitchison Distance
#'
#' Computes Aitchison distances between compositional profiles.
#'
#' If only `x` is supplied, pairwise Aitchison distances are computed between
#' all rows of the matrix. If both `x` and `y` are supplied, the Aitchison
#' distance between two compositional vectors is returned.
#'
#' @param x A numeric matrix, numeric data frame, or numeric vector containing
#' strictly positive compositional values.
#' @param y An optional numeric vector representing a second composition.
#' If omitted, pairwise distances between all rows of `x` are computed.
#'
#' @return
#' If `y` is `NULL`, an object of class `"dist"` containing the pairwise
#' Aitchison distances between the rows of `x`.
#'
#' If `y` is supplied, a single numeric value corresponding to the Aitchison
#' distance between `x` and `y`.
#'
#' @details
#' The Aitchison distance is computed as the Euclidean distance between the
#' centered log-ratio (CLR) transformed compositions.
#'
#' Because the CLR transformation involves logarithms, all components of the
#' input compositions must be strictly positive. Therefore, compositions
#' containing zero values must be corrected before calling this function.
#'
#' Zero values may be replaced using the count zero multiplicative method
#' implemented in [zCompositions::cmultRepl()]. For a matrix of compositional
#' profiles, zero replacement can be performed as follows:
#'
#' ```
#' matProfiles <- zCompositions::cmultRepl(matProfiles, method = "CZM",
#'                                         output = "prop")
#' ```
#'
#' Each row of the matrix is treated as an independent composition, and the
#' resulting rows are returned as proportions that sum to one.
#'
#' When the distance is calculated between two vectors containing zeros, the
#' vectors can first be combined into a matrix:
#'
#' ```
#' xy <- rbind(x, y)
#'
#' xy <- zCompositions::cmultRepl(xy, method = "CZM", output = "prop")
#' ```
#'
#' Zero replacement is intentionally not performed internally by
#' `aitchisonDist()`. This allows the user to control the zero-replacement
#' method and avoids repeating the correction when several distances are
#' calculated from the same matrix.
#'
#' @examples
#' # Separate profiles:
#' profile_1 <- c(0.20, 0.30, 0.50)
#' profile_2 <- c(0.25, 0.25, 0.50)
#' profile_3 <- c(0.30, 0.20, 0.50)
#'
#' # Profiles matrix:
#' profilesMatrix <- matrix(c(profile_1, profile_2, profile_3),
#'                          nrow = 3, byrow = TRUE)
#'
#' # Aitchison distance of the entire profile matrix:
#' aitchisonDist(profilesMatrix)
#'
#' # Aitchison distance for two specific profiles:
#' aitchisonDist(profile_1, profile_2)
#'
#' # For a matrix of compositional profiles containing zeros,
#' # these values must be imputed:
#' profiles_with_zeros <- matrix(
#'     c(0.20, 0.00, 0.80,
#'       0.25, 0.25, 0.50,
#'       0.00, 0.30, 0.70),
#'     nrow = 3,
#'     byrow = TRUE)
#'
#' profiles_czm <- zCompositions::cmultRepl(
#'     profiles_with_zeros,
#'     method = "CZM",
#'     output = "prop")
#'
#' aitchisonDist(profiles_czm)
#'
#' @export
aitchisonDist <- function(x, y = NULL) {
  if (is.null(y)) {
    if (!is.matrix(x) && !is.data.frame(x))
      stop(
        "'x' must be a matrix or data frame ",
        "when 'y' is not provided."
      )

    if (is.data.frame(x) &&
        !all(vapply(x, is.numeric, logical(1)))) {
      stop("All columns of 'x' must be numeric.")
    }

    x <- as.matrix(x)

    if (any(x <= 0))
      stop("'x' must contain only positive values.")

    Y <- log(x)
    Y <- Y - rowMeans(Y)

    return(stats::dist(Y))
  }

  if (!is.numeric(x) || !is.numeric(y))
    stop("'x' and 'y' must be numeric vectors.")

  if (any(x <= 0))
    stop("'x' must contain only positive values.")

  if (any(y <= 0))
    stop("'y' must contain only positive values.")

  if (length(x) != length(y))
    stop("'x' and 'y' must have the same length.")

  if (!is.null(names(x)) &&
      !is.null(names(y)) &&
      !identical(names(x), names(y))) {
    stop("'x' and 'y' must have components in the same order.")
  }

  sqrt(sum((.clr(x) - .clr(y))^2))
}
