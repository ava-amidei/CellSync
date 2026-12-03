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
#>             PC1        PC2          PC3         PC4
#> [1,] -0.9747934 -0.5159445  0.996403152 -0.01415285
#> [2,]  1.0783607 -0.3824070  0.011608314  0.08394299
#> [3,] -0.8367328 -1.4775826 -0.721159457 -0.02260533
#> [4,]  1.9329117  0.4863632  0.003575855 -0.05740855
#> [5,] -1.1997463  1.8895708 -0.290427864  0.01022374
```
