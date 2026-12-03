# Validate numeric scalar

Ensure a numeric(1) value with optional bounds.

## Usage

``` r
.validate_numeric_scalar(
  x,
  name,
  allow_null = FALSE,
  finite = TRUE,
  min = NULL,
  max = NULL
)
```

## Arguments

- x:

  numeric(1) or NULL; value to validate.

- name:

  character(1); name used in error messages.

- allow_null:

  logical(1); whether to allow NULL.

- finite:

  logical(1); whether to require finite values.

- min:

  numeric(1) or NULL; minimum allowed value.

- max:

  numeric(1) or NULL; maximum allowed value.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_numeric_scalar(1, "x", min = 0)
```
