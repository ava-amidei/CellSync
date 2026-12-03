# Validate data.frame input

Ensure \`x\` is a data.frame and optionally non-empty.

## Usage

``` r
.validate_data_frame(x, name = "data", allow_empty = FALSE)
```

## Arguments

- x:

  data.frame; object to validate.

- name:

  character(1); name used in error messages.

- allow_empty:

  logical(1); whether to allow zero rows.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_data_frame(data.frame(a = 1), "df")
```
