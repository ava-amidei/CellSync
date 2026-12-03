# Coerce to matrix

Convert matrix-like inputs to a base matrix.

## Usage

``` r
as_matrix(x)
```

## Arguments

- x:

  matrix-like object.

## Value

matrix.

## Examples

``` r
as_matrix(data.frame(a = 1:2, b = 3:4))
#>      a b
#> [1,] 1 3
#> [2,] 2 4
```
