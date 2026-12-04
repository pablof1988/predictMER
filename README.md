# predictMER

<!-- badges: start -->
<!-- badges: end -->

`predictMER` is an R package for classifying bacterial mercury resistance (**mer**) genes using compositional **k-mer frequency profiles** and **Aitchison distance**.

The package compares the compositional profile of an unknown DNA sequence against reference centroids representing different **mer gene families**, allowing rapid classification without sequence alignment.

---

## Features

- Classification of DNA sequences into **mer gene families**.
- Alignment-free classification based on **k-mer composition**.
- Compositional data analysis using:
  - Count Zero Multiplicative (CZM) replacement.
  - Centered log-ratio (CLR) transformation.
  - Aitchison distance.
- Interactive MDS visualization with optional colors for groups or clusters.
- Internal reference dataset containing curated **mer** gene sequences.

---

## Installation

`predictMER` is currently available only through GitHub.

Before installing the package, install the required dependencies.

### CRAN packages

```r
install.packages(c(
  "matrixStats",
  "zCompositions",
  "heatmaply",
  "viridisLite",
  "plotly"
))
```

### Bioconductor packages

If Bioconductor is not installed:

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install(version = "3.23")
```

Then install the required Bioconductor packages:

```r
BiocManager::install(c("Biostrings", "S4Vectors"))
```

Finally, install `predictMER` from GitHub:

```r
install.packages("devtools")

devtools::install_github("pablof1988/predictMER")
```


---

## Included datasets

The package includes three reference datasets, all based on the same 11 reference centroids.

### `merSequences`

```r
data(merSequences)
```

A `DNAStringSet` object containing curated nucleotide sequences representing the mercury resistance (**mer**) gene families included in the package.

Sequence metadata can be accessed using

```r
S4Vectors::mcols(merSequences)
```

The available metadata include:

- `mer_cluster`: one of the 11 internal model groups (`merA_1`, `merA_2`, and the other nine genes).

- `mer_class`: mer gene family.
- `gene_id`: sequence identifier.
- `organism`: source organism.
- `product`: annotated gene product.
- `source_db`: source database.
- `length_bp`: sequence length in base pairs.

This dataset is intended for examples, demonstrations and methodological evaluation.

---

### `merData`

```r
data(merData)
```

`merData` is the internal reference object used by the prediction engine.

It contains all the information required by `predictMER()` to classify unknown DNA sequences into the supported **mer** gene families. The reference model has 11 internal centroids for 10 biological gene families. Among other components, it stores the reference compositional models, metadata describing the supported classes, and the auxiliary information required during the prediction process.

Under normal use, users do **not** need to load this large object: `predictMER()` loads the compact `merCentroids11` reference matrix by default.

The object is exported primarily to ensure transparency, reproducibility, and to facilitate methodological research. Advanced users may inspect its contents or use it as a starting point for developing customized classifiers based on alternative reference datasets.

---

## Methodology

The classification workflow consists of:

1. Construction of k-mer frequency profiles (k = 4).
2. CZM replacement of zero counts.
3. CLR transformation.
4. Calculation of Aitchison distances.
5. Assignment to the closest reference centroid.
6. Optional MDS visualization.


---

## Cluster visualization with MDS

`plotMDS()` accepts an optional `groups` vector, such as the assignments
returned by `aitchisonKmedians()`. Each group is displayed in a different color
and identified in the legend and hover text.

```r
library(predictMER)
data(merData)

# Profiles have already undergone CZM zero replacement.
profiles_merA <- merData$matProfilesCZM[merData$indicesByMer$merA, ]
clusters <- aitchisonKmedians(
  profmatrix = profiles_merA, g = 3, seed = 123, verbose = FALSE
)

# Display the sequences colored by cluster.
plotMDS(merData$distancesByMer$merA, groups = clusters$cluster)

# Append centers after the sequences and project all points together.
profiles_cluster <- rbind(profiles_merA, clusters$centers)
dist_cluster <- aitchisonDist(profiles_cluster)
plotMDS(
  distances = dist_cluster,
  nMers = nrow(profiles_merA),
  labelSeqs = "merA sequences",
  labelNewSeqs = "Cluster centers",
  groups = clusters$cluster
)
```

`nMers` counts the original sequences, not the clusters. `groups` must have
exactly `nMers` entries without missing values, in the same order as those
sequences in the distance matrix; vector names are not used for matching.
When `nMers` is omitted, every point must have a group assignment.

With `groups`, sequences are circles colored using the `"Dark 3"` HCL palette;
additional points, including cluster centers, are red diamonds in a separate
category. Centers do not inherit their cluster's color. Without `groups`, the
previous display is retained: blue circles for original sequences and red
circles for additional points. Group assignments change only the appearance;
MDS coordinates and explained-variance percentages are calculated from distances.

---

## Author

Pablo Flores Muñoz
Escuela Superior Politécnica de Chimborazo (ESPOCH)
Riobamba, Ecuador



---

## Eleven-centroid model (2026)

- Ten biological gene families are reported to users; merA has two internal reference centroids (`merA_1`, `merA_2`).
- The `merData`, `merSequences` and `merCentroids11` datasets are regenerated together using `data-raw/actualizar_merData_11.R`.
- When updating the reference sequences, set `recalculateProfiles <- TRUE` in that script.
- For Shiny, call `predictMER(sequences = x, returnDetails = TRUE)` and use its output to visualize the prediction, Aitchison distances and MDS coordinates.
- Install a reviewed, versioned release on the server; do not automatically execute new GitHub commits in production.
