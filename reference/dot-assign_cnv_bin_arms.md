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
