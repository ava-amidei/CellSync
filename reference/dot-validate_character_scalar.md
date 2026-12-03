# Validate character scalar

Ensure a character(1) value, optionally allowing NULL or empty strings.

## Usage

``` r
.validate_character_scalar(x, name, allow_null = FALSE, allow_empty = FALSE)
```

## Arguments

- x:

  character(1) or NULL; value to validate.

- name:

  character(1); name used in error messages.

- allow_null:

  logical(1); whether to allow NULL.

- allow_empty:

  logical(1); whether to allow empty strings.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_character_scalar("x", "name")
```
