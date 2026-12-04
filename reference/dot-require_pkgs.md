# Require packages

Ensure packages are installed. Packages are never attached to the user's
search path; package code calls them through \`pkg::fn()\` or the
namespace imports.

## Usage

``` r
.require_pkgs(pkgs, attach = FALSE)
```

## Arguments

- pkgs:

  character vector; package names.

- attach:

  ignored; kept so existing calls keep working.

## Value

Invisible TRUE when all packages are available.
