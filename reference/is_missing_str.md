# Detect missing-like strings

Identify NA-like string values (e.g., "", "NA", "NULL").

## Usage

``` r
is_missing_str(x)
```

## Arguments

- x:

  character vector (any length).

## Value

logical vector indicating missing-like entries.

## Examples

``` r
is_missing_str(c("NA", "value", ""))
#> [1]  TRUE FALSE  TRUE
```
