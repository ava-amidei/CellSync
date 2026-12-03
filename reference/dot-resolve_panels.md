# Resolve panel and LOH panel definitions

Combine explicit inputs with a panel config file or defaults.

## Usage

``` r
.resolve_panels(panel = NULL, loh_panel = NULL, panel_config_path = NULL)
```

## Arguments

- panel:

  character vector or NULL; panel gene symbols.

- loh_panel:

  character vector or NULL; LOH panel gene symbols.

- panel_config_path:

  character(1) or NULL; path to config CSV.

## Value

list with \`panel\` and \`loh_panel\` character vectors.

## Examples

``` r
.resolve_panels(panel = c("TP53"), loh_panel = c("TP53"))
#> $panel
#> [1] "TP53"
#> 
#> $loh_panel
#> [1] "TP53"
#> 
```
