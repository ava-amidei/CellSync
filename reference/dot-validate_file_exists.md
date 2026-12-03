# Validate file existence

Ensure a path is provided and exists on disk.

## Usage

``` r
.validate_file_exists(path, name, allow_null = FALSE)
```

## Arguments

- path:

  character(1) or NULL; file path to validate.

- name:

  character(1); name used in error messages.

- allow_null:

  logical(1); whether to allow NULL.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
tmp <- tempfile()
file.create(tmp)
#> [1] TRUE
.validate_file_exists(tmp, "tmp")
```
