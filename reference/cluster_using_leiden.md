# Cluster coordinates using Leiden

Run Leiden clustering on a kNN graph built from coordinates.

## Usage

``` r
cluster_using_leiden(coords, k = 30, resolution = 0.5)
```

## Arguments

- coords:

  numeric matrix; rows are cells, columns are dimensions.

- k:

  integer(1); number of nearest neighbors.

- resolution:

  numeric(1); Leiden resolution parameter.

## Value

integer vector of cluster assignments (length = nrow(coords)).

## Examples

``` r
set.seed(1)
coords <- rbind(matrix(rnorm(100), ncol = 2),
                matrix(rnorm(100, mean = 6), ncol = 2))
table(cluster_using_leiden(coords, k = 10, resolution = 0.5))
#> 
#>  1  2  3 
#> 32 18 50 
```
