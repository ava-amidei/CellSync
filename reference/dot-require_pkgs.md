# Require packages

Ensure packages are installed and optionally attach them.

## Usage

``` r
.require_pkgs(pkgs, attach = FALSE)
```

## Arguments

- pkgs:

  character vector; package names.

- attach:

  logical(1); whether to attach packages to the search path.

## Value

Invisible TRUE when all packages are available.

## Examples

``` r
.require_pkgs("stats")
```
