# Compute PCA embedding from VAF

Perform PCA on filtered VAF matrix for selected cells.

## Usage

``` r
vaf_pca_embedding(sce, cells, cfg = default_cell_classification_config())
```

## Arguments

- sce:

  SingleCellExperiment; must contain VAF assay (and optionally DP).

- cells:

  integer or character vector; cells to include.

- cfg:

  list; configuration list with thresholds.

## Value

numeric matrix of PC scores (cells x components), or NULL.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("matrixStats", quietly = TRUE)) {
  vaf <- matrix(runif(20), nrow = 4)
  dp <- matrix(10, nrow = 4, ncol = 5)
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(VAF = vaf, DP = dp))
  vaf_pca_embedding(sce, cells = seq_len(ncol(sce)))
}
#>             PC1        PC2        PC3           PC4
#> [1,]  1.2559631  0.5112093 -0.3045035 -0.1453399808
#> [2,] -2.5119310  0.3607346  0.2700764 -0.0389262652
#> [3,] -0.1314431 -0.3540328 -1.2666842  0.0790570244
#> [4,]  0.4826780 -1.6256566  0.6700474  0.0000786768
#> [5,]  0.9047331  1.1077454  0.6310640  0.1051305448
```
