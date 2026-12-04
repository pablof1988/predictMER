# Run after source("data-raw/actualizar_merData_11.R") and installation.
load("data/merData.rda")
load("data/merSequences.rda")
load("data/merCentroids11.rda")
stopifnot(length(merData$indicesByMer) == 11L,
          length(merData$distancesByMer) == 11L,
          length(merData$merCentroids) == 11L,
          identical(rownames(merCentroids11), names(merData$merCentroids)),
          isTRUE(all.equal(merCentroids11,
                           do.call(rbind, merData$merCentroids))),
          identical(as.character(S4Vectors::mcols(merSequences)$mer_cluster),
                    as.character(merData$metadata$mer_cluster)))
print(dim(merCentroids11))
print(table(S4Vectors::mcols(merSequences)$mer_cluster))
