#' Processed mercury resistance gene dataset
#'
#' A processed dataset containing k-mer compositional profiles, Aitchison
#' distance matrices, and compositional centroids for mercury resistance
#' gene families included in \code{merSequences}. This dataset is intended
#' to provide reproducible examples and support downstream analyses performed
#' by the functions implemented in the \pkg{predictMER} package.
#'
#' @format A named list with eight elements:
#' \describe{
#'   \item{parameters}{
#'   A list containing the processing parameters:
#'   \describe{
#'     \item{k}{Length of the k-mers used to compute compositional profiles
#'     (k = 4).}
#'     \item{kmers}{Character vector containing the names of the 256
#'     tetranucleotides (4-mer combinations of A, C, G, and T).}
#'     \item{zero_method}{Method used for zero-value replacement before
#'     compositional analysis ("CZM").}
#'     \item{distance}{Distance metric used to compare compositional profiles
#'     ("Aitchison").}
#'   }}
#'
#'   \item{metadata}{
#'   Metadata associated with each sequence stored in
#'   \code{merSequences}, including the 11-group mer_cluster assignment.}
#'
#'   \item{matProfiles}{
#'   Matrix of relative k-mer frequencies calculated from all sequences.
#'   Rows correspond to sequences and columns correspond to tetranucleotides.
#'   }
#'
#'   \item{matProfilesCZM}{
#'   Matrix of compositional profiles after zero replacement using the
#'   Count Zero Multiplicative (CZM) method.}
#'
#'   \item{allDistances}{
#'   A \code{dist} object containing pairwise Aitchison distances among
#'   all processed sequences.}
#'
#'   \item{indicesByMer}{
#'   List containing row indices for 11 reference groups, including
#'   merA_1 and merA_2.}
#'
#'   \item{distancesByMer}{
#'   Named list of \code{dist} objects containing pairwise Aitchison
#'   distances computed independently within each of the 11 groups.}
#'
#'   \item{merCentroids}{
#'   Named list containing the compositional median (Aitchison centroid)
#'   of each of the 11 reference groups.}
#' }
#'
#' @details
#' The compositional profiles were calculated from the sequences included in
#' \code{merSequences} using tetranucleotide relative frequencies
#' (\eqn{k = 4}). Zero values were replaced using the Count Zero
#' Multiplicative (CZM) method prior to computing Aitchison distances and
#' compositional medians.
#'
#' This dataset is primarily intended for reproducible examples, visualization,
#' methodological validation, and as the reference dataset used by the
#' prediction functions implemented in \pkg{predictMER}.
#'
#' @source
#' The sequences originate from the NCBI nucleotide database and were curated
#' as described in the documentation of \code{\link{merSequences}}.
#'
#' @seealso
#' \code{\link{merSequences}},
#' \code{\link{aitchisonDist}},
#' \code{\link{compmedian}}
#'
#' @examples
#' data(merData)
#'
#' names(merData)
#'
#' merData$parameters
#'
#' head(merData$matProfiles)
#'
#' merData$merCentroids$merA_1
#' merData$merCentroids$merA_2
#'
#' @name merData
#' @docType data
#' @keywords datasets
#'
#' @usage data("merData")
"merData"
