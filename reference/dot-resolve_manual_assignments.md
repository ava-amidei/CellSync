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
