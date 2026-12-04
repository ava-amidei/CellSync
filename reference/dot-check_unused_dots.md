# Warn about unused dots

Emit a warning if \`dots\` contains names that do not match any prefix.

## Usage

``` r
.check_unused_dots(dots, prefixes, fn_name = "function")
```

## Arguments

- dots:

  list; typically \`list(...)\`.

- prefixes:

  character vector; prefixes considered "used".

- fn_name:

  character(1); function name used in warnings.

## Value

Invisible NULL.
