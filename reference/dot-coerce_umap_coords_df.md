# Coerce UMAP coordinates to a data.frame

Coerce UMAP coordinates to a data.frame

## Usage

``` r
.coerce_umap_coords_df(umap_coords, cells = NULL)
```

## Arguments

- umap_coords:

  matrix or data.frame; must contain UMAP1/UMAP2 or at least 2 columns.

- cells:

  character vector or NULL; cell identifiers when not provided in
  \`umap_coords\`.

## Value

data.frame with columns \`cell\`, \`UMAP1\`, \`UMAP2\`.

## Examples

``` r
.coerce_umap_coords_df(matrix(rnorm(4), ncol = 2), cells = c("c1", "c2"))
#>   cell      UMAP1      UMAP2
#> 1    1  1.0743459  1.1139524
#> 2    2 -0.6650882 -0.2458964
```
