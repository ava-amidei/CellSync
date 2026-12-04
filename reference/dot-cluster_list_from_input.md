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
