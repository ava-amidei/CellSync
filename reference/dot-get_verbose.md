# Resolve verbosity flag

Interpret a verbosity flag, falling back to an option if \`verbose\` is
NULL.

## Usage

``` r
.get_verbose(verbose, default = TRUE)
```

## Arguments

- verbose:

  logical(1) or NULL; user-supplied verbosity flag.

- default:

  logical(1); value to return if no option is set.

## Value

logical(1) indicating whether to emit verbose messages.

## Examples

``` r
.get_verbose(NULL)
#> [1] TRUE
.get_verbose(TRUE)
#> [1] TRUE
```
