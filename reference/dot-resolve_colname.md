# Resolve column name from candidates

Match a list of candidate column names against a data.frame or
DataFrame, using case-insensitive comparison as a fallback.

## Usage

``` r
.resolve_colname(df, candidates, error_if_missing = TRUE)
```

## Arguments

- df:

  data.frame or S4Vectors::DataFrame; table to inspect.

- candidates:

  character vector; candidate column names to match.

- error_if_missing:

  logical(1); whether to error if no match is found.

## Value

character(1) column name or NULL if not found and \`error_if_missing\`
is FALSE.

## Examples

``` r
df <- data.frame(a = 1, b = 2)
.resolve_colname(df, c("B", "b"))
#> [1] "b"
```
