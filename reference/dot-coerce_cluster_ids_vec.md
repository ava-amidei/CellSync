# Coerce cluster IDs to a named vector

Coerce cluster IDs to a named vector

## Usage

``` r
.coerce_cluster_ids_vec(clusters, cells = NULL)
```

## Arguments

- clusters:

  integer vector or data.frame with \`cell\` and \`cluster_id\`.

- cells:

  character vector or NULL; expected cell order.

## Value

named integer vector of cluster IDs.

## Examples

``` r
.coerce_cluster_ids_vec(c(1, 2), cells = c("c1", "c2"))
#> c1 c2 
#>  1  2 
```
