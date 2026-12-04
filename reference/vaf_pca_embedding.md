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
#>             PC1         PC2        PC3        PC4
#> [1,] -2.6019395  0.07990043 -0.2495116  0.2093135
#> [2,]  1.0026777 -1.36035146  0.1217987  0.4111588
#> [3,] -0.1159983  0.37046891  1.0172250 -0.2593824
#> [4,]  1.3202809  1.35678988 -0.3263843  0.2646663
#> [5,]  0.3949792 -0.44680776 -0.5631277 -0.6257562
```
