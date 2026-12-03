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
if (FALSE) { # \dontrun{
coords <- matrix(rnorm(40), ncol = 2)
cluster_using_leiden(coords, k = 5, resolution = 0.5)
} # }
```
