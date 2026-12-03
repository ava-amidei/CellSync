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

## Examples

``` r
.check_unused_dots(list(foo = 1, bar = 2), prefixes = "foo_", fn_name = "demo")
#> Warning: demo received unused arguments: foo, bar
```
