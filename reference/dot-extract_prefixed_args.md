# Extract prefixed arguments from dots

Split \`dots\` into prefixed arguments and remaining arguments.

## Usage

``` r
.extract_prefixed_args(dots, prefix)
```

## Arguments

- dots:

  list; typically \`list(...)\`.

- prefix:

  character(1); prefix to match.

## Value

list with elements \`args\` (extracted list) and \`remaining\`
(unmatched list).

## Examples

``` r
.extract_prefixed_args(list(qc_alpha = 1, beta = 2), "qc_")
#> $args
#> $args$alpha
#> [1] 1
#> 
#> 
#> $remaining
#> $remaining$beta
#> [1] 2
#> 
#> 
```
