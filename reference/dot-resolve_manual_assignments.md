# Resolve manual cluster assignments

Resolve manual cluster assignments

## Usage

``` r
.resolve_manual_assignments(assignment_spec, cluster_id, sample_vec)
```

## Arguments

- assignment_spec:

  list; manual assignment specification.

- cluster_id:

  integer vector; cluster IDs per cell.

- sample_vec:

  character vector; sample IDs per cell.

## Value

character vector of labels ("tumor", "reference", "ambiguous", or NA).

## Examples

``` r
spec <- list(tumor_clusters = c(1), reference_clusters = c(2))
.resolve_manual_assignments(spec, c(1, 2), c("S1", "S1"))
#> [1] "tumor"     "reference"
```
