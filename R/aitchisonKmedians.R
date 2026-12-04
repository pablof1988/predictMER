#' K-Medians Clustering Using Aitchison Distance
#'
#' Performs partitioning clustering of compositional profiles using the
#' Aitchison distance and compositional medians as cluster centers.
#'
#' @param profmatrix A numeric matrix or data frame in which rows represent
#' compositional profiles and columns represent their components. All values
#' must be finite and strictly positive.
#' @param g A positive integer specifying the number of clusters.
#' @param maxit A positive integer specifying the maximum number of iterations
#' for each initialization. The default is `100`.
#' @param nstart A positive integer specifying the number of random
#' initializations. The solution with the smallest total within-cluster loss is
#' returned. The default is `10`.
#' @param tol A positive numeric value specifying the convergence tolerance for
#' the maximum Aitchison distance between the old and updated cluster centers.
#' The default is `1e-6`.
#' @param verbose A logical value indicating whether information about the
#' initializations, convergence, empty clusters, and total loss should be
#' printed. The default is `TRUE`.
#' @param seed An optional integer used to initialize the random-number
#' generator. When `NULL`, the current random-number generator state is used.
#'
#' @details
#' The function implements a k-medians-type algorithm adapted to compositional
#' data. At each iteration, the procedure:
#'
#' \enumerate{
#'   \item assigns each profile to the closest cluster center using the
#'   Aitchison distance;
#'   \item updates each cluster center using the compositional median computed
#'   by [compmedian()];
#'   \item repeats these steps until the cluster assignments remain unchanged,
#'   the maximum change in the centers is smaller than `tol`, or `maxit`
#'   iterations are reached.
#' }
#'
#' The objective function minimized by the algorithm is the sum of the
#' Aitchison distances between each compositional profile and its assigned
#' cluster center. Therefore, distances are not squared.
#'
#' The algorithm is run `nstart` times using different randomly selected
#' initial centers. The solution with the smallest total loss is retained.
#' Increasing `nstart` can reduce the probability of obtaining a poor local
#' optimum, although it also increases computation time.
#'
#' Because the centered log-ratio transformation involves logarithms, all
#' components must be strictly positive. Profiles containing zero values must
#' be corrected before calling this function. Zero replacement may be
#' performed using the count zero multiplicative method:
#'
#' ```
#' profmatrix <- zCompositions::cmultRepl(profmatrix, method = "CZM",
#'                                        output = "prop")
#' ```
#'
#' Zero replacement is not performed internally so that the preprocessing
#' method remains under the user's control and is not repeated unnecessarily.
#'
#' If an empty cluster occurs during the iterative procedure, its center is
#' reinitialized using a randomly selected profile.
#'
#' Cluster labels are arbitrary. For example, cluster `1` from one run may
#' correspond to cluster `3` from another run. Consequently, cluster solutions
#' should not be compared directly using their numeric labels. Partition
#' stability can instead be evaluated using measures such as the adjusted Rand
#' index.
#'
#' Results can vary between runs because the initial centers are selected
#' randomly. Set `seed` to obtain reproducible results. Reproducibility does
#' not necessarily imply that the clustering solution is stable.
#'
#' @return A list containing:
#'
#' \describe{
#'   \item{cluster}{
#'   A factor indicating the cluster assigned to each compositional profile.
#'   When `profmatrix` has row names, these are assigned to the resulting
#'   cluster memberships.
#'   }
#'
#'   \item{centers}{
#'   A numeric matrix containing the compositional median of each cluster.
#'   Rows represent clusters and columns represent compositional components.
#'   }
#'
#'   \item{tot_loss}{
#'   The total within-cluster loss, calculated as the sum of the Aitchison
#'   distances between each profile and its assigned center.
#'   }
#'
#'   \item{dist}{
#'   A numeric vector containing the Aitchison distance between each profile
#'   and its assigned cluster center.
#'   }
#'
#'   \item{iter}{
#'   The number of iterations performed for the selected initialization.
#'   }
#'
#'   \item{converged}{
#'   A logical value indicating whether the selected solution satisfied one of
#'   the convergence criteria before reaching `maxit`.
#'   }
#'
#'   \item{init_idx}{
#'   An integer vector containing the row indices selected as the initial
#'   centers for the retained solution.
#'   }
#'
#'   \item{start}{
#'   The initialization number that produced the retained solution.
#'   }
#' }
#'
#' @references
#' Aitchison, J. (1986). \emph{The Statistical Analysis of Compositional
#' Data}. Chapman and Hall.
#'
#' @examples
#' profiles <- matrix(
#'     c(0.60, 0.30, 0.10,
#'       0.55, 0.35, 0.10,
#'       0.10, 0.30, 0.60,
#'       0.15, 0.25, 0.60,
#'       0.30, 0.40, 0.30,
#'       0.35, 0.40, 0.25),
#'     nrow = 6,
#'     byrow = TRUE)
#'
#' rownames(profiles) <- paste0("profile_", seq_len(nrow(profiles)))
#'
#' result <- aitchisonKmedians(profiles, g = 2, seed = 123)
#' result$cluster
#' result$centers
#' result$tot_loss
#'
#' # For a matrix of compositional profiles containing zeros,
#' # these values must be imputed:
#' profiles_with_zeros <- matrix(
#'     c(0.60, 0.40, 0.00,
#'       0.55, 0.35, 0.10,
#'       0.00, 0.30, 0.70,
#'       0.10, 0.25, 0.65),
#'     nrow = 4,
#'     byrow = TRUE)
#'
#' profiles_czm <- zCompositions::cmultRepl(profiles_with_zeros,
#'                                          method = "CZM", output = "prop")
#'
#' result <- aitchisonKmedians(profiles_czm, g = 2, seed = 123)
#'
#' @seealso
#' [aitchisonDist()], [compmedian()], [plotMDS()] for visualizing the
#' assignments with `groups = result$cluster`.
#'
#' @export
aitchisonKmedians <- function(profmatrix, g, maxit = 100, nstart = 10,
                              tol = 1e-6, verbose = TRUE, seed = NULL) {
  if (is.data.frame(profmatrix)) {
    if (!all(vapply(profmatrix, is.numeric, logical(1)))) {
      stop("All columns of 'profmatrix' must be numeric.")
    }
    profmatrix <- as.matrix(profmatrix)
  }

  if (!is.matrix(profmatrix) || !is.numeric(profmatrix)) {
    stop("'profmatrix' must be a numeric matrix or data frame.")
  }

  if (anyNA(profmatrix) || any(!is.finite(profmatrix))) {
    stop("'profmatrix' must not contain missing or non-finite values.")
  }

  if (any(profmatrix <= 0)) {
    stop("'profmatrix' must contain only positive values. ",
         "Replace zeros before running the algorithm.")
  }

  n <- nrow(profmatrix)
  K <- as.integer(g)

  if (length(K) != 1L || is.na(K) || K < 1L || K > n) {
    stop("'g' must be an integer between 1 and the number of rows.")
  }

  if (length(nstart) != 1L || nstart < 1L) {
    stop("'nstart' must be a positive integer.")
  }

  if (length(maxit) != 1L || maxit < 1L) {
    stop("'maxit' must be a positive integer.")
  }

  if (length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("'tol' must be a positive finite value.")
  }

  if (!is.null(seed)) {
    set.seed(seed)
  }

  rownames_prof <- rownames(profmatrix)

  best_tot_loss <- Inf
  best_result <- NULL

  for (start in seq_len(nstart)) {
    if (verbose) {
      cat("Initialization", start, "of", nstart, "\n")
    }

    init_idx <- sample(seq_len(n), K, replace = FALSE)

    centers <- profmatrix[init_idx, , drop = FALSE]
    rownames(centers) <- paste0("center_", seq_len(K))

    cluster <- rep(NA_integer_, n)
    iter <- 0L
    converged <- FALSE

    while (iter < maxit) {
      iter <- iter + 1L

      ## Assignment step
      dist_mat <- matrix(NA_real_, nrow = n, ncol = K)

      for (k in seq_len(K)) {
        center_k <- centers[k, ]

        dist_mat[, k] <- apply(profmatrix, 1, function(x) {
          aitchisonDist(as.numeric(x), as.numeric(center_k))
        })
      }

      new_cluster <- max.col(-dist_mat, ties.method = "first")

      ## Convergence based on unchanged assignments
      if (!anyNA(cluster) && all(new_cluster == cluster)) {
        converged <- TRUE
        if (verbose) {
          cat("  Converged at iteration", iter, "\n")
        }
        break
      }

      cluster <- new_cluster

      ## Update step
      new_centers <- centers
      empty_clusters <- integer(0)

      for (k in seq_len(K)) {
        idx_k <- which(cluster == k)

        if (length(idx_k) == 0L) {
          empty_clusters <- c(empty_clusters, k)
          next
        }

        submat <- profmatrix[idx_k, , drop = FALSE]
        new_centers[k, ] <- compmedian(submat)
      }

      ## Empty-cluster treatment
      if (length(empty_clusters) > 0L) {
        if (verbose) {
          cat("  Empty clusters:", empty_clusters, "-> reinitialized\n")
        }

        replacement_idx <- sample(seq_len(n),length(empty_clusters),
                                  replace = FALSE)

        for (j in seq_along(empty_clusters)) {
          k <- empty_clusters[j]
          new_centers[k, ] <- profmatrix[replacement_idx[j], ]
        }
      }

      ## Change in centers
      center_change <- numeric(K)

      for (k in seq_len(K)) {
        center_change[k] <- aitchisonDist(as.numeric(centers[k, ]),
                                          as.numeric(new_centers[k, ]))
      }

      centers <- new_centers

      if (max(center_change) < tol) {
        converged <- TRUE

        if (verbose) {
          cat("  Change in centers < tol at iteration", iter, "\n")
        }
        break
      }
    }

    ## Final assignment using the definitive centers
    final_dist_mat <- matrix(NA_real_, nrow = n, ncol = K)

    for (k in seq_len(K)) {
      center_k <- centers[k, ]
      final_dist_mat[, k] <- apply(profmatrix, 1, function(x) {
        aitchisonDist(as.numeric(x), as.numeric(center_k))
      })
    }

    cluster <- max.col(-final_dist_mat, ties.method = "first")
    final_dist <- final_dist_mat[cbind(seq_len(n), cluster)]
    tot_loss <- sum(final_dist)

    if (verbose) {
      cat("  Total loss:", tot_loss, "\n")
    }

    if (tot_loss < best_tot_loss) {
      best_tot_loss <- tot_loss

      best_result <- list(
        cluster = cluster,
        centers = centers,
        tot_loss = tot_loss,
        dist = final_dist,
        iter = iter,
        converged = converged,
        init_idx = init_idx,
        start = start
      )
    }
  }

  best_result$cluster <- factor(best_result$cluster, levels = seq_len(K))

  rownames(best_result$centers) <- paste0("cluster_", seq_len(K))

  names(best_result$cluster) <- rownames_prof
  names(best_result$dist) <- rownames_prof

  if (verbose) {
    cat("Best total loss:", best_result$tot_loss, "\n")
  }

  best_result
}
