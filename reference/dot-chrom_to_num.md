# Convert chromosome labels to numeric codes

Convert chromosome labels to numeric codes

## Usage

``` r
.chrom_to_num(chrom)
```

## Arguments

- chrom:

  character vector (any length); chromosome labels like "chr1" or "X".

## Value

integer vector with X-\>23 and Y-\>24.

## Examples

``` r
.chrom_to_num(c("chr1", "X", "Y"))
#> [1]  1 23 24
```
