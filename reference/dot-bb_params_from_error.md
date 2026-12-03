# Derive beta-binomial parameters from an error table

Map error-model parameters to variant keys, filling missing with
defaults.

## Usage

``` r
.bb_params_from_error(error_df, keys)
```

## Arguments

- error_df:

  data.frame or NULL; must include \`variant_key\`, \`beta-binomial_a\`,
  \`beta-binomial_b\`, and \`Mean error\` columns.

- keys:

  character vector; variant keys to match.

## Value

list with numeric vectors \`a\` and \`b\` aligned to \`keys\`.

## Examples

``` r
err <- data.frame(variant_key = "chr1:1:A/T",
                  `beta-binomial_a` = 1, `beta-binomial_b` = 10,
                  `Mean error` = 0.01,
                  check.names = FALSE)
.bb_params_from_error(err, c("chr1:1:A/T", "chr1:2:G/C"))
#> $a
#> [1] 1.00 0.11
#> 
#> $b
#> [1] 10.00 10.89
#> 
```
