# Select clusters for manual labeling

Select clusters for manual labeling

## Usage

``` r
.select_clusters_for_label(sel, cluster_id, sample_vec, cluster_key = NULL)
```

## Arguments

- sel:

  list, character, or numeric; selector for clusters.

- cluster_id:

  integer vector; cluster IDs per cell.

- sample_vec:

  character vector; sample IDs per cell.

- cluster_key:

  character vector or NULL; precomputed keys.

## Value

logical vector indicating selected cells.

## Examples

``` r
.select_clusters_for_label(c(1, 2), c(1, 2), c("S1", "S1"))
#> [1] TRUE TRUE
```
