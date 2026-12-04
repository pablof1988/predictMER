#' Interactive MDS plot of sequence distances
#'
#' Performs classical multidimensional scaling (MDS) on a distance matrix and
#' displays the first two dimensions in an interactive scatter plot using
#' \pkg{plotly}. Points can be colored by group, including cluster assignments.
#' The percentage of explained variance associated with each displayed dimension
#' is shown in the axis labels.
#'
#' @param distances A symmetric numeric distance matrix or an object of class
#'   \code{\link[stats:dist]{dist}}. The diagonal must contain zeros and the
#'   matrix must not contain missing values.
#' @param nMers Integer specifying the number of original sequences represented
#'   in \code{distances}. If \code{NULL} (default), all objects are considered
#'   original sequences. This is a number of objects, not a number of groups.
#' @param labelSeqs Character string identifying the original sequences in hover
#'   text and, when \code{groups = NULL}, in the legend.
#' @param labelNewSeqs Character string identifying the additional objects
#'   (e.g., new sequences or centroids) in the legend and hover text.
#' @param groups Optional vector or factor assigning a group to each of the
#'   first \code{nMers} objects, in distance-matrix order. Its length must
#'   equal \code{nMers}, with no missing values. For example, use
#'   \code{clusters$cluster} returned by \code{\link{aitchisonKmedians}}.
#'   If \code{NULL} (default), original sequences share one color.
#'
#' @return
#' A \pkg{plotly} interactive scatter plot showing the first two
#' classical MDS dimensions, with group colors when \code{groups} is supplied.
#' The returned object can be displayed or further customized using \pkg{plotly}.
#'
#' @details
#' Classical multidimensional scaling is performed using
#' \code{\link[stats:cmdscale]{cmdscale}} with two dimensions. The percentages
#' displayed on the axis labels correspond to the proportion of the total
#' positive eigenvalues explained by each dimension.
#'
#' The first \code{nMers} objects are treated as original sequences. All
#' remaining objects are treated as additional points, such as compositional
#' centroids. Original sequences must therefore precede additional objects in
#' the distance matrix.
#'
#' When \code{groups = NULL}, original sequences are blue circles and additional
#' objects are red circles. When \code{groups} is supplied, original sequences
#' are circles colored by group using the \code{"Dark 3"} HCL palette, and
#' additional objects are red diamonds. Group labels appear in the legend and
#' hover text. Additional objects form a separate category; they are not
#' assigned to groups and do not inherit the colors of their clusters.
#'
#' Group assignments are matched by position, not by vector names. Supply them
#' in exactly the same order as the first \code{nMers} rows of the distance
#' matrix. If \code{nMers = NULL}, every object is treated as an original
#' sequence, so \code{groups} must have one entry per object. Unused factor
#' levels are dropped before colors are assigned.
#'
#' Grouping affects only the appearance of the plot. This function does not
#' compute clusters, and group assignments do not change the MDS coordinates
#' or explained-variance percentages. Cluster assignments can be obtained with
#' \code{\link{aitchisonKmedians}} and passed through its \code{cluster} element.
#'
#' @seealso
#' \code{\link{aitchisonDist}}, \code{\link{aitchisonKmedians}}
#'
#' @examples
#' data(merData)
#'
#' ## MDS of the original merB sequences
#' merBsequences <- merData$matProfilesCZM[merData$indicesByMer$merB, ]
#' merBdistances <- aitchisonDist(merBsequences)
#' plotMDS(merBdistances)
#'
#' ## Add the compositional centroid of merB
#' profiles <- rbind(merBsequences, CENTER = merData$merCentroids$merB)
#' distMat <- aitchisonDist(profiles)
#' plotMDS(distances = distMat, nMers = nrow(merBsequences),
#'         labelSeqs = "merB sequences", labelNewSeqs = "Centroid")
#'
#' ## Color a small example by cluster
#' profiles <- rbind(
#'     c(0.60, 0.30, 0.10), c(0.55, 0.35, 0.10),
#'     c(0.10, 0.30, 0.60), c(0.15, 0.25, 0.60),
#'     c(0.30, 0.40, 0.30), c(0.35, 0.40, 0.25)
#' )
#' rownames(profiles) <- paste0("profile_", seq_len(nrow(profiles)))
#' clusters <- aitchisonKmedians(profiles, g = 3, seed = 123, verbose = FALSE)
#'
#' ## With no additional points, nMers can be omitted
#' plotMDS(aitchisonDist(profiles), groups = clusters$cluster)
#'
#' ## Append the centers after the sequences and show them as red diamonds
#' profilesWithCenters <- rbind(profiles, clusters$centers)
#' plotMDS(
#'     distances = aitchisonDist(profilesWithCenters),
#'     nMers = nrow(profiles),
#'     labelSeqs = "Sequences",
#'     labelNewSeqs = "Cluster centers",
#'     groups = clusters$cluster
#' )
#'
#' @export
plotMDS <- function(distances, nMers = NULL, labelSeqs = "Main sequences",
                      labelNewSeqs = "New sequences", groups = NULL) {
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
  if (!is.null(groups)) {
    if (!is.atomic(groups) || !is.null(dim(groups)) ||
        length(groups) != nMers || anyNA(groups)) {
      stop("'groups' must be a vector of length 'nMers' without missing values.")
    }
    groups <- droplevels(factor(groups))
  }
  rownms <- rownames(distances)

  if (is.null(rownms)) {rownms <- paste0("Object_", seq_len(n_objects))
  }

  # Classical multidimensional scaling
  mds <- stats::cmdscale(stats::as.dist(distances), k = 2, eig = TRUE)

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
  mds_df$size <- ifelse(mds_df$point_type == labelSeqs, 5, 10)
  mds_df$opacity <- ifelse(mds_df$point_type == labelSeqs, 0.7, 0.8)

  mds_df$color_group <- as.character(mds_df$point_type)
  mds_df$hover <- paste0(mds_df$label, "<br>Type: ", mds_df$point_type)
  palette <- setNames(c("#56B4E9", "#D73027"),
                      c(labelSeqs, labelNewSeqs))
  point_symbols <- setNames(c("circle", "circle"),
                            c(labelSeqs, labelNewSeqs))

  if (!is.null(groups)) {
    group_labels <- paste0("Group: ", levels(groups))
    mds_df$color_group[seq_len(nMers)] <- paste0("Group: ", groups)
    mds_df$hover[seq_len(nMers)] <- paste0(
      mds_df$hover[seq_len(nMers)], "<br>Group: ", groups)
    palette <- setNames(grDevices::hcl.colors(length(group_labels), "Dark 3"),
                        group_labels)
    if (nMers < n_objects) {
      # Keep the additional-object category separate from group labels.
      additional_label <- make.unique(c(group_labels, labelNewSeqs))[
        length(group_labels) + 1L]
      mds_df$color_group[seq.int(nMers + 1L, n_objects)] <- additional_label
      palette <- c(palette, setNames("#000000", additional_label))
    }
    point_symbols[labelNewSeqs] <- "x"
  }
  mds_df$color_group <- factor(mds_df$color_group, levels = names(palette))

  plotly::plot_ly(data = mds_df, x = ~Dim1, y = ~Dim2, type = "scatter",
                  mode = "markers", text = ~hover,
                  hoverinfo = "text", color = ~color_group,
                  colors = palette, symbol = ~point_type,
                  symbols = point_symbols,
                  marker = list(size = ~size, opacity = ~opacity,
                                line = list(width = 0.5))) |>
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
