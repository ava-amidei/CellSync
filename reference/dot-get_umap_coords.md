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
