# Clean panel gene symbols

Uppercase, trim, drop empty values, and remove duplicates.

## Usage

``` r
.clean_panel_genes(x)
```

## Arguments

- x:

  atomic vector (any length) or NULL; gene symbols.

## Value

character vector of cleaned gene symbols.

## Examples

``` r
.clean_panel_genes(c(" TP53 ", "tp53", NA, ""))
#> [1] "TP53"
```
