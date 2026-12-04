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
