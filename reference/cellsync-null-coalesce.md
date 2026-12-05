# Null-coalescing helper

Return \`a\` if it is not NULL; otherwise return \`b\`.

## Usage

``` r
a %||% b
```

## Arguments

- a:

  any R object (any length); primary value.

- b:

  any R object (any length); fallback value used when \`a\` is NULL.

## Value

The value of \`a\` if not NULL, otherwise \`b\`.

## Details

Not exported: R (\>= 4.4.0) provides the same operator in base, so
exporting it would only mask \`base::
