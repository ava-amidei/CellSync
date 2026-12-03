# Extract UMAP coordinates from a SingleCellExperiment

Pull UMAP coordinates from \`reducedDims(sce)\` or from colData columns.

## Usage

``` r
.get_umap_coords(sce)
```

## Arguments

- sce:

  SingleCellExperiment; object with \`reducedDim("UMAP")\` or colData
  columns \`UMAP1/UMAP2\`, \`UMAP_1/UMAP_2\`, or \`umap\*\` variants.

## Value

data.frame with columns \`UMAP_1\` and \`UMAP_2\`, or NULL if not found.

## Examples

``` r
if (requireNamespace("SingleCellExperiment", quietly = TRUE)) {
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(counts = matrix(1, 2, 2)))
  SingleCellExperiment::reducedDim(sce, "UMAP") <- matrix(c(0, 1, 1, 0), ncol = 2)
  .get_umap_coords(sce)
}
#>   UMAP_1 UMAP_2
#> 1      0      1
#> 2      1      0
```
