# Test panel membership

Test panel membership

## Usage

``` r
.in_panel(sym_str, panel)
```

## Arguments

- sym_str:

  character(1); gene symbol string (may contain delimiters).

- panel:

  character vector; panel gene symbols.

## Value

logical(1) indicating whether any symbol is in the panel.

## Examples

``` r
.in_panel("TP53", c("TP53", "RB1"))
#> [1] TRUE
```
