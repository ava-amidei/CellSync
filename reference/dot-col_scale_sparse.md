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
