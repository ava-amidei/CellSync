# Split UMAP coordinates by sample

Split UMAP coordinates by sample

## Usage

``` r
.umap_list_from_input(umap_coords, feat)
```

## Arguments

- umap_coords:

  list, matrix, or data.frame; UMAP coordinates.

- feat:

  data.frame; must include \`cell\` and \`sample\` columns.

## Value

list of coordinate matrices keyed by sample.
