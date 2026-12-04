# Update the official 11-centroid predictMER reference dataset.
# Run ONCE from the package root (where DESCRIPTION is located).
# The original mathematical functions of the package are not modified.
# On future updates to the nucleotide dataset, set recalculateProfiles <- TRUE.

library(Biostrings)
library(zCompositions)
source("R/compositional-utils.R")
source("R/aitchisonDist.R")
source("R/compmedian.R")
source("R/aitchisonKmedians.R")

load("data/merSequences.rda")
load("data/merData.rda")
recalculateProfiles <- FALSE

merClass <- as.character(S4Vectors::mcols(merSequences)$mer_class)
stopifnot(length(merClass) == length(merSequences),
          !anyNA(merClass), sum(merClass == "merA") > 2L)

if(recalculateProfiles){
  merData$matProfiles <- Biostrings::oligonucleotideFrequency(
    merSequences, width = 4, step = 1, as.prob = TRUE)
  rownames(merData$matProfiles) <- names(merSequences)
  merData$matProfilesCZM <- zCompositions::cmultRepl(
    merData$matProfiles, method = "CZM", output = "prop")
  merData$allDistances <- aitchisonDist(merData$matProfilesCZM)
}

profMatrix <- merData$matProfilesCZM
stopifnot(nrow(profMatrix) == length(merSequences),
          identical(rownames(profMatrix), names(merSequences)),
          ncol(profMatrix) == 256L)

indxMerA <- which(merClass == "merA")
clustersMerA <- aitchisonKmedians(profMatrix[indxMerA, , drop = FALSE],
                                  g = 2, nstart = 30, verbose = FALSE,
                                  seed = 2026)
merCluster <- merClass
merCluster[indxMerA] <- paste0("merA_", as.integer(clustersMerA$cluster))
groups <- c("merA_1", "merA_2", "merB", "merC", "merD", "merE",
            "merF", "merG", "merP", "merR", "merT")
indicesByMer <- split(seq_along(merCluster), factor(merCluster, levels = groups))
stopifnot(length(indicesByMer) == 11L,
          all(lengths(indicesByMer) > 0L))

merCentroids <- lapply(indicesByMer,
                       function(i) compmedian(profMatrix[i, , drop = FALSE]))
merCentroids11 <- do.call(rbind, merCentroids)
stopifnot(identical(dim(merCentroids11), c(11L, 256L)))

# Compare with the previously verified 11-centroid model before replacing it.
if(file.exists("data/merCentroids11.rda")){
  previous <- new.env(parent = emptyenv())
  load("data/merCentroids11.rda", envir = previous)
  if(!isTRUE(all.equal(merCentroids11, previous$merCentroids11,
                       tolerance = 1e-6))){
    stop("The recalculated centroids differ from the previous model. ",
         "Review cluster membership before overwriting the dataset.")
  }
}

# Reuse the full sequence-to-sequence distances, which remain valid.
distMatrix <- as.matrix(merData$allDistances)
stopifnot(nrow(distMatrix) == length(merSequences))
distancesByMer <- lapply(indicesByMer,
                        function(i) stats::as.dist(distMatrix[i, i, drop = FALSE]))
rm(distMatrix)

S4Vectors::mcols(merSequences)$mer_cluster <- merCluster
merData$metadata <- S4Vectors::mcols(merSequences)
merData$indicesByMer <- indicesByMer
merData$distancesByMer <- distancesByMer
merData$merCentroids <- merCentroids
merData$parameters$reference_groups <- groups

# Three datasets now refer to exactly the same 11-group model.
save(merSequences, file = "data/merSequences.rda", compress = "gzip")
save(merData, file = "data/merData.rda", compress = "gzip")
save(merCentroids11, file = "data/merCentroids11.rda", compress = "xz")
cat("Updated model:", length(merCentroids), "centroids;",
    length(merSequences), "reference sequences.\n")
print(table(merCluster))
