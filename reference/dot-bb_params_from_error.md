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
