# Extract a vector from metadata

Return the first non-missing column among \`candidates\` as a character
vector.

## Usage

``` r
coerce_vec_from_meta(meta, candidates)
```

## Arguments

- meta:

  data.frame or DataFrame; metadata table.

- candidates:

  character vector; candidate column names.

## Value

character vector (length = nrow(meta)).

## Examples

``` r
coerce_vec_from_meta(data.frame(a = c("x", "y")), c("a", "b"))
#> [1] "x" "y"
```
