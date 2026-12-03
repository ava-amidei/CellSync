# Emit a message conditionally

Call \`message()\` only when \`verbose\` is TRUE.

## Usage

``` r
.vmsg(verbose, ...)
```

## Arguments

- verbose:

  logical(1); whether to emit a message.

- ...:

  any R objects (any length); passed to \`message()\`.

## Value

Invisible NULL.

## Examples

``` r
.vmsg(TRUE, "hello")
#> hello
```
