# Get first panel gene in a string

Get first panel gene in a string

## Usage

``` r
.first_panel_gene(sym_str, panel)
```

## Arguments

- sym_str:

  character(1); gene symbol string (may contain delimiters).

- panel:

  character vector; panel gene symbols.

## Value

character(1) first matching gene or NA.

## Examples

``` r
.first_panel_gene("TP53;RB1", c("RB1", "TP53"))
#> [1] "TP53"
```
