# Build sample-specific cluster keys

Build sample-specific cluster keys

## Usage

``` r
.make_cluster_key(sample_vec, cluster_id)
```

## Arguments

- sample_vec:

  character vector; sample IDs per cell.

- cluster_id:

  integer vector; cluster IDs per cell.

## Value

character vector of keys like "sample_k01".

## Examples

``` r
.make_cluster_key(c("S1", "S1"), c(1, 2))
#> [1] "S1_k01" "S1_k02"
```
