# Scale columns of a sparse matrix

Divide each column of a \`dgCMatrix\` by \`denom\`, then multiply by
\`multiply\`.

## Usage

``` r
.col_scale_sparse(M, denom, multiply = 1)
```

## Arguments

- M:

  dgCMatrix; sparse matrix to scale.

- denom:

  numeric vector (length = ncol(M)); per-column denominators.

- multiply:

  numeric(1); multiplier applied after division.

## Value

dgCMatrix with scaled non-zero entries.

## Examples

``` r
if (requireNamespace("Matrix", quietly = TRUE)) {
  M <- Matrix::Matrix(matrix(1, 4, 3), sparse = TRUE)
  .col_scale_sparse(M, denom = rep(2, ncol(M)))
}
#> 4 x 3 sparse Matrix of class "dgCMatrix"
#>                 
#> [1,] 0.5 0.5 0.5
#> [2,] 0.5 0.5 0.5
#> [3,] 0.5 0.5 0.5
#> [4,] 0.5 0.5 0.5
```
