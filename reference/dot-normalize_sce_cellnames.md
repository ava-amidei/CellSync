# Normalize SCE cell names

Ensure \`colnames(sce)\` and \`rownames(colData(sce))\` are set;
propagate to altExps.

## Usage

``` r
.normalize_sce_cellnames(sce)
```

## Arguments

- sce:

  SingleCellExperiment.

## Value

SingleCellExperiment with normalized cell names.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 1, 1)))
  .normalize_sce_cellnames(sce)
}
#> class: SingleCellExperiment 
#> dim: 1 1 
#> metadata(0):
#> assays(1): counts
#> rownames: NULL
#> rowData names(0):
#> colnames(1): cell_1
#> colData names(0):
#> reducedDimNames(0):
#> mainExpName: NULL
#> altExpNames(0):
```
