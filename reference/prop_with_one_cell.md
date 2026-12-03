# Proportion with one-cell pseudocount

Compute mutation proportion with a one-cell pseudocount when the count
is zero.

## Usage

``` r
prop_with_one_cell(ngt_group_mat)
```

## Arguments

- ngt_group_mat:

  matrix-like; NGT values for a group of cells.

## Value

numeric vector of proportions (length = nrow(ngt_group_mat)).

## Examples

``` r
prop_with_one_cell(matrix(c(0, 1, 2, NA), nrow = 2))
#> [1] 0.5 1.0
```
