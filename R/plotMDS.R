#' Interactive MDS plot of sequence distances
#'
#' Performs classical multidimensional scaling (MDS) on a distance matrix and
#' displays the first two dimensions in an interactive scatter plot using
#' \pkg{plotly}. The percentage of explained variance associated with each
#' displayed dimension is shown in the axis labels.
#'
#' Optionally, the function distinguishes the original sequences from one or
#' more additional objects (e.g., newly classified sequences or compositional
#' centroids). The first \code{nMers} objects are considered the original
#' sequences, whereas all subsequent objects are highlighted using a different
#' color and symbol.
#'
#' @param distances A symmetric numeric distance matrix or an object of class
#'   \code{\link[stats:dist]{dist}}. The diagonal must contain zeros and the
#'   matrix must not contain missing values.
#' @param nMers Integer specifying the number of original sequences represented
#'   in \code{distances}. If \code{NULL} (default), all objects are considered
#'   original sequences.
#' @param labelSeqs Character string used in the legend to identify the original
#'   sequences.
#' @param labelNewSeqs Character string used in the legend to identify the
#'   additional objects (e.g., new sequences or centroids).
#'
#' @return
#' A \pkg{plotly} interactive scatter plot showing the first two
#' classical MDS dimensions.
#'
#' @details
#' Classical multidimensional scaling is performed using
#' \code{\link[stats:cmdscale]{cmdscale}} with two dimensions. The percentages
#' displayed on the axis labels correspond to the proportion of the total
#' positive eigenvalues explained by each dimension.
#'
#' If \code{nMers} is smaller than the number of objects in
#' \code{distances}, the remaining objects are treated as additional points and
#' are displayed using a different color and symbol. This feature is useful for
#' visualizing the location of newly classified sequences or compositional
#' centroids relative to the original sequence set.
#'
#' @examples
#' data(merData)
#'
#' ## MDS of the original merB sequences
#' merBsequences <- merData$matProfilesCZM[merData$indicesByMer$merB, ]
#' merBdistances <- aitchisonDist(merBsequences)
#'
#' plotMDS(merBdistances)
#'
#' ## Add the compositional centroid of merB
#' profiles <- rbind(merBsequences, CENTER = merData$merCentroids$merB)
#' distMat <- aitchisonDist(profiles)
#'
#' plotMDS (distances = distMat, nMers = nrow(merBsequences),
#'          labelSeqs = "merB sequences", labelNewSeqs = "Centroid")
#'
#' @export
plotMDS <- function(distances, nMers = NULL, labelSeqs = "Main sequences",
                      labelNewSeqs = "New sequences") {
  distances <- as.matrix(distances)

  if (!is.numeric(distances)) {
    stop("'distances' must be a numeric matrix.")
  }

  if (nrow(distances) != ncol(distances)) {
    stop("'distances' must be a square matrix.")
  }

  if (nrow(distances) < 2L) {
    stop("'distances' must contain at least two objects.")
  }

  if (anyNA(distances)) {
    stop("'distances' must not contain missing values.")
  }

  if (!isSymmetric(distances, tol = sqrt(.Machine$double.eps))) {
    stop("'distances' must be symmetric.")
  }

  if (any(abs(diag(distances)) > sqrt(.Machine$double.eps))) {
    stop("The diagonal of 'distances' must contain zeros.")
  }

  n_objects <- nrow(distances)

  if (is.null(nMers)) {
    nMers <- n_objects
  }

  if (length(nMers) != 1L || !is.numeric(nMers) || is.na(nMers) || nMers < 1L ||
      nMers > n_objects || nMers != as.integer(nMers)) {
    stop("'nMers' must be a single integer between 1 and ", n_objects, ".")
  }

  nMers <- as.integer(nMers)
  rownms <- rownames(distances)

  if (is.null(rownms)) {rownms <- paste0("Object_", seq_len(n_objects))
  }

  # Classical multidimensional scaling
  mds <- cmdscale(as.dist(distances), k = 2, eig = TRUE)

  eigs <- mds$eig
  positive_eigs <- eigs[eigs > 0]

  if (length(positive_eigs) < 2L) {
    stop("The distance matrix does not provide ", "two positive MDS dimensions.")
  }

  var_exp <- 100 * eigs / sum(positive_eigs)

  point_type <- rep(labelSeqs, n_objects)

  if (nMers < n_objects) {
    point_type[seq.int(nMers + 1L, n_objects)] <- labelNewSeqs
  }

  mds_df <- data.frame(Dim1 = mds$points[, 1L], Dim2 = mds$points[, 2L],
                       label = rownms,
                       point_type = factor(point_type,
                                           levels = c(labelSeqs, labelNewSeqs)),
                       stringsAsFactors = FALSE)
  mds_df$size <- ifelse(mds_df$point_type == labelSeqs, 5, 7)
  mds_df$opacity <- ifelse(mds_df$point_type == labelSeqs, 0.7, 1)

  plotly::plot_ly(data = mds_df, x = ~Dim1, y = ~Dim2, type = "scatter",
                  mode = "markers",
                  text = ~paste0(label, "<br>Type: ", point_type),
                  hoverinfo = "text", color = ~point_type,
                  colors = setNames(c("#56B4E9", "#D73027"),
                                    c(labelSeqs, labelNewSeqs)),
                  symbol = ~point_type,
                  symbols = setNames(c("circle", "circle"),
                                     c(labelSeqs, labelNewSeqs)),
                  marker = list(size = ~size, opacity = ~opacity,
                    line = list(width = 0.5))
                  ) |>
    plotly::layout(xaxis = list(title = paste0("Dimension 1 (",
                                               round(var_exp[1L], 2), "%)"),
                                zeroline = TRUE),
      yaxis = list(title = paste0("Dimension 2 (", round(var_exp[2L], 2), "%)"),
                   zeroline = TRUE),
      hovermode = "closest",
      legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.1,
                    yanchor = "top")
      )
}
