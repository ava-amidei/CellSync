# Validate integer-like scalar

Ensure a numeric scalar represents an integer, with optional bounds.

## Usage

``` r
.validate_integer_scalar(x, name, allow_null = FALSE, min = NULL, max = NULL)
```

## Arguments

- x:

  numeric(1) or NULL; value to validate.

- name:

  character(1); name used in error messages.

- allow_null:

  logical(1); whether to allow NULL.

- min:

  numeric(1) or NULL; minimum allowed value.

- max:

  numeric(1) or NULL; maximum allowed value.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_integer_scalar(2, "n", min = 1)
```
