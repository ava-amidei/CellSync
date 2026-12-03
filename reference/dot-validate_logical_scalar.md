# Validate logical scalar

Ensure a logical(1) value (optionally allowing NULL).

## Usage

``` r
.validate_logical_scalar(x, name, allow_null = FALSE)
```

## Arguments

- x:

  logical(1) or NULL; value to validate.

- name:

  character(1); name used in error messages.

- allow_null:

  logical(1); whether to allow NULL.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_logical_scalar(TRUE, "flag")
```
