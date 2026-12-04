# Remap cluster IDs with optional per-sample maps

Remap cluster IDs with optional per-sample maps

## Usage

``` r
.remap_cluster_ids(cluster_ids, sample_vec, cluster_id_map)
```

## Arguments

- cluster_ids:

  integer vector; original cluster IDs.

- sample_vec:

  character vector; sample IDs per cell.

- cluster_id_map:

  named vector or named list of vectors by sample.

## Value

integer vector of remapped cluster IDs.
