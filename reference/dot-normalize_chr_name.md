# Normalize chromosome names to UCSC style

Ensure chromosome names start with "chr".

## Usage

``` r
.normalize_chr_name(x)
```

## Arguments

- x:

  character vector (any length).

## Value

character vector with "chr" prefix.

## Examples

``` r
.normalize_chr_name(c("1", "chr2", "X"))
#> [1] "chr1" "chr2" "chrX"
```
