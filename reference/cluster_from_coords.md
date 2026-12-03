# Cluster coordinates with configured method

Choose clustering method (hclust, kmeans, or leiden) based on \`cfg\`.

## Usage

``` r
cluster_from_coords(coords, cfg)
```

## Arguments

- coords:

  matrix-like; rows are cells, columns are dimensions.

- cfg:

  list; configuration list with clustering parameters.

## Value

integer vector of cluster assignments.

## Examples

``` r
coords <- matrix(rnorm(40), ncol = 2)
cfg <- default_cell_classification_config()
cluster_from_coords(coords, cfg)
#>  [1] 1 2 2 1 2 3 4 2 2 1 2 2 3 2 2 1 3 2 3 4
#> attr(,"selected_k")
#> [1] 4
```
