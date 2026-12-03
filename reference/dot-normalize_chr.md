# Normalize chromosome labels

Ensure chromosome strings are prefixed with "chr".

## Usage

``` r
.normalize_chr(x)
```

## Arguments

- x:

  character vector (any length).

## Value

character vector with "chr" prefix.

## Examples

``` r
.normalize_chr(c("1", "chr2", "X"))
#> [1] "chr1" "chr2" "chrX"
```
