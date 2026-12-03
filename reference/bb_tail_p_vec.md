# Vectorized beta-binomial upper-tail p-values

Vectorized beta-binomial upper-tail p-values

## Usage

``` r
bb_tail_p_vec(k_vec, n_vec, a_vec, b_vec)
```

## Arguments

- k_vec:

  numeric vector; successes.

- n_vec:

  numeric vector; trials.

- a_vec:

  numeric vector; alpha parameters.

- b_vec:

  numeric vector; beta parameters.

## Value

numeric vector of p-values.

## Examples

``` r
bb_tail_p_vec(c(1, 2), c(10, 10), c(1, 1), c(10, 10))
#> [1] 0.5000000 0.2368421
```
