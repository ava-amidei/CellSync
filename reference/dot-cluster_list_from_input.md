# Split cluster IDs by sample

Split cluster IDs by sample

## Usage

``` r
.cluster_list_from_input(clusters, feat)
```

## Arguments

- clusters:

  list, vector, or data.frame of cluster IDs.

- feat:

  data.frame; must include \`cell\` and \`sample\` columns.

## Value

list of integer vectors keyed by sample.

## Examples

``` r
feat <- data.frame(cell = c("c1", "c2"), sample = c("S1", "S1"))
.cluster_list_from_input(c(1, 2), feat)
#> $S1
#> c1 c2 
#>  1  2 
#> 
```
