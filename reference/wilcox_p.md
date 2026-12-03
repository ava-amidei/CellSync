# Wilcoxon p-value helper

Compute a Wilcoxon rank-sum p-value for two numeric vectors.

## Usage

``` r
wilcox_p(x, y)
```

## Arguments

- x:

  numeric vector; group 1 values.

- y:

  numeric vector; group 2 values.

## Value

numeric(1) p-value (returns 1 when insufficient data).

## Examples

``` r
wilcox_p(c(1, 2, 3), c(1, 1, 1))
#> [1] 0.1967056
```
