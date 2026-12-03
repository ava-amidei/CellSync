# Assign chromosome arms to CNV bins

Map CNV bin midpoints to p/q arms using boundary definitions.

## Usage

``` r
.assign_cnv_bin_arms(chrom, pos, arm_boundaries)
```

## Arguments

- chrom:

  character vector; chromosome labels.

- pos:

  numeric vector; positions (e.g., bin midpoints).

- arm_boundaries:

  data.frame; must contain \`chrom\`, \`arm\`, \`start\`, \`end\`.

## Value

character vector of arm labels ("p"/"q") or NA.

## Examples

``` r
bounds <- data.frame(chrom = c("chr1", "chr1"), arm = c("p", "q"),
                     start = c(1, 125e6), end = c(124e6, 249e6))
.assign_cnv_bin_arms(c("chr1", "chr1"), c(1e6, 200e6), bounds)
#> [1] "p" "q"
```
