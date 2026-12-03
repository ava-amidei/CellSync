# Scale rows of a sparse matrix

Left-multiply by \`diag(1/denom)\` for a \`dgCMatrix\`.

## Usage

``` r
.row_scale_sparse(M, denom)
```

## Arguments

- M:

  dgCMatrix; sparse matrix to scale.

- denom:

  numeric vector (length = nrow(M)); per-row denominators.

## Value

dgCMatrix with scaled rows.

## Examples

``` r
if (requireNamespace("Matrix", quietly = TRUE)) {
  M <- Matrix::Matrix(matrix(1, 4, 3), sparse = TRUE)
  .row_scale_sparse(M, denom = rep(2, nrow(M)))
}
#> 4 x 3 sparse Matrix of class "dgCMatrix"
#>                 
#> [1,] 0.5 0.5 0.5
#> [2,] 0.5 0.5 0.5
#> [3,] 0.5 0.5 0.5
#> [4,] 0.5 0.5 0.5
```
