# Build hg38 chromosome layout table

Build hg38 chromosome layout table

## Usage

``` r
.build_hg38_chrom_df(x_chr = 1:22, include_chrX = TRUE)
```

## Arguments

- x_chr:

  integer vector or character vector; chromosomes to include.

- include_chrX:

  logical(1); include chrX when TRUE.

## Value

data.frame with chromosome lengths and cumulative offsets.
