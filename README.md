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
- Interactive MDS visualization of classified sequences.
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

devtools::install_github("YOUR_USERNAME/predictMER")
```

Replace `YOUR_USERNAME` with your GitHub username.

---

## Included datasets

The package includes two internal datasets.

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

It contains all the information required by `predictMER()` to classify unknown DNA sequences into the supported **mer** gene families. Among other components, it stores the reference compositional models, metadata describing the supported classes, and the auxiliary information required during the prediction process.

Under normal use, users do **not** need to load or manipulate this object directly, since it is automatically accessed by `predictMER()`.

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

## Author

Pablo Flores Muñoz
Escuela Superior Politécnica de Chimborazo (ESPOCH)
Riobamba, Ecuador


