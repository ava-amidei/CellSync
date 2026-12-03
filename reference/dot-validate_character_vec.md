# Validate character vector

Ensure a character vector, optionally allowing NULL or empty vectors.

## Usage

``` r
.validate_character_vec(x, name, allow_null = FALSE, allow_empty = FALSE)
```

## Arguments

- x:

  character vector or NULL; value to validate.

- name:

  character(1); name used in error messages.

- allow_null:

  logical(1); whether to allow NULL.

- allow_empty:

  logical(1); whether to allow length-0 vectors.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_character_vec(c("a", "b"), "chars")
```
