#' Interactive heatmap of a distance matrix
#'
#' Generates an interactive heatmap from a distance matrix. The heatmap
#' displays pairwise distances between sequences and provides hover
#' information identifying the two sequences associated with each cell.
#'
#' @param distances A distance object of class \code{"dist"} or a numeric
#'   square matrix containing pairwise distances. Row and column names must
#'   be available to generate the hover information.
#'
#' @param title An optional character string specifying the title of the
#'   heatmap. The default is \code{NULL}.
#'
#' @return
#' A \code{plotly} object containing an interactive heatmap. Sequence labels
#' are hidden from the axes but remain available through the hover
#' information.
#'
#' @details
#' The input object is converted to a symmetric matrix using
#' \code{\link[base]{as.matrix}}. Colors represent the magnitude of the
#' pairwise distances, with the color scale generated using
#' \code{\link[viridisLite]{viridis}}.
#'
#' Hierarchical clustering is not performed because both \code{Rowv} and
#' \code{Colv} are set to \code{FALSE}. Therefore, the original ordering of
#' the sequences in the distance matrix is preserved.
#'
#' This function is intended primarily for moderate-sized distance matrices,
#' such as those corresponding to individual mercury resistance gene
#' families. Very large matrices may require substantial memory and
#' processing time because the interactive heatmap and its hover information
#' are generated for every matrix cell.
#'
#' @examples
#' data(merData)
#'
#' # Interactive heatmap of the merT gene family
#' heatMap(merData$distancesByMer$merT,
#'         title = "Aitchison distances among merT sequences")
#'
#' @seealso
#' \code{\link{merData}},
#' \code{\link[heatmaply]{heatmaply}}
#'
#' @importFrom heatmaply heatmaply
#' @importFrom viridisLite viridis
#' @importFrom plotly layout
#'
#' @export
heatMap <- function(distances, title = NULL){
  distances <- as.matrix(distances)
  rownms <- rownames(distances)
  colnms <- colnames(distances)

  # Personalised hover
  hover_txt <- outer(rownms, colnms, function(r, c) paste0(r, " \u2194 ", c))

  p_hm <- heatmaply(distances,
                    colors = viridisLite::viridis,
                    Rowv = FALSE, Colv = FALSE,
                    scale = "none", hide_colorbar = FALSE,
                    plot_method = "plotly",
                    custom_hovertext = hover_txt)

  # Delete labels
  plotly::layout(p_hm,
                 xaxis = list(showticklabels = FALSE),
                 yaxis = list(showticklabels = FALSE),
                 title = title,
                 margin = list(t = 30))
}

