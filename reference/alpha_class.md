# Classify alpha-missense scores

Map numeric scores into likely benign, ambiguous, or likely pathogenic
bins.

## Usage

``` r
alpha_class(x)
```

## Arguments

- x:

  numeric vector (any length); alpha-missense scores.

## Value

character vector with classes: "likely_benign", "ambiguous", or
"likely_pathogenic".

## Examples

``` r
alpha_class(c(0.2, 0.4, 0.8))
#> [1] "likely_benign"     "ambiguous"         "likely_pathogenic"
```
