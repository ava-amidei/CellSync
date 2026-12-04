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
