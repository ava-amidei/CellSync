# Remap cluster IDs using a named map

Remap cluster IDs using a named map

## Usage

``` r
.remap_cluster_ids_simple(cluster_ids, cluster_id_map)
```

## Arguments

- cluster_ids:

  integer vector; original cluster IDs.

- cluster_id_map:

  named vector; names are old IDs, values are new IDs.

## Value

integer vector of remapped cluster IDs.

## Examples

``` r
.remap_cluster_ids_simple(c(1, 2), c("1" = 10, "2" = 20))
#> [1] 10 20
```
