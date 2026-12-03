# Validate required columns

Ensure all required columns are present in a data.frame/DataFrame.

## Usage

``` r
.validate_cols_exist(df, cols, name = "data")
```

## Arguments

- df:

  data.frame or S4Vectors::DataFrame; table to validate.

- cols:

  character vector; required column names.

- name:

  character(1); name used in error messages.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_cols_exist(data.frame(a = 1, b = 2), c("a"))
```
