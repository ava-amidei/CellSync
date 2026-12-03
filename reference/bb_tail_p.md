# Beta-binomial upper-tail p-value

Compute P(X \>= k) for a beta-binomial distribution.

## Usage

``` r
bb_tail_p(k, n, a, b)
```

## Arguments

- k:

  numeric(1); number of successes.

- n:

  numeric(1); number of trials.

- a:

  numeric(1); beta-binomial alpha parameter.

- b:

  numeric(1); beta-binomial beta parameter.

## Value

numeric(1) p-value.

## Examples

``` r
bb_tail_p(3, 10, 1, 20)
#> [1] 0.02955665
```
