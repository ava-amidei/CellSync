# Convert numeric chromosome codes to labels

Convert numeric chromosome codes to labels

## Usage

``` r
.chrom_num_to_chr(chrom_num)
```

## Arguments

- chrom_num:

  integer or character vector; numeric chromosome codes.

## Value

character vector like "chr1", "chrX", "chrY".

## Examples

``` r
.chrom_num_to_chr(c(1, 23, 24))
#> [1] "chr1" "chrX" "chrY"
```
