# Get first LOH panel gene in a string

Get first LOH panel gene in a string

## Usage

``` r
.first_loh_gene(sym_str, loh_panel)
```

## Arguments

- sym_str:

  character(1); gene symbol string (may contain delimiters).

- loh_panel:

  character vector; LOH panel gene symbols.

## Value

character(1) first matching gene or NA.

## Examples

``` r
.first_loh_gene("TP53;RB1", c("RB1", "TP53"))
#> [1] "TP53"
```
