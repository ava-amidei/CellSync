# Test LOH panel membership

Test LOH panel membership

## Usage

``` r
.in_loh_panel(sym_str, loh_panel)
```

## Arguments

- sym_str:

  character(1); gene symbol string (may contain delimiters).

- loh_panel:

  character vector; LOH panel gene symbols.

## Value

logical(1) indicating whether any symbol is in the LOH panel.

## Examples

``` r
.in_loh_panel("TP53", c("TP53", "RB1"))
#> [1] TRUE
```
