# Split UMAP coordinates by sample

Split UMAP coordinates by sample

## Usage

``` r
.umap_list_from_input(umap_coords, feat)
```

## Arguments

- umap_coords:

  list, matrix, or data.frame; UMAP coordinates.

- feat:

  data.frame; must include \`cell\` and \`sample\` columns.

## Value

list of coordinate matrices keyed by sample.

## Examples

``` r
feat <- data.frame(cell = c("c1", "c2"), sample = c("S1", "S1"))
umap <- matrix(rnorm(4), ncol = 2)
rownames(umap) <- c("c1", "c2")
.umap_list_from_input(umap, feat)
#> $S1
#>      UMAP1     UMAP2
#> 1 1.924343 0.7487913
#> 2 1.298393 0.5562243
#> 
```
