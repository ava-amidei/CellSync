# Validate matrix-like input

Accept a matrix, data.frame, or Matrix::Matrix.

## Usage

``` r
.validate_matrixlike(x, name = "matrix", allow_empty = FALSE)
```

## Arguments

- x:

  matrix, data.frame, or Matrix; object to validate.

- name:

  character(1); name used in error messages.

- allow_empty:

  logical(1); whether to allow zero rows/cols.

## Value

Invisible TRUE if validation passes.

## Examples

``` r
.validate_matrixlike(matrix(1, 1, 1), "mat")
```
