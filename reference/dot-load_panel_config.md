# Load panel configuration from CSV

Read panel and LOH panel definitions from a CSV file.

## Usage

``` r
.load_panel_config(path)
```

## Arguments

- path:

  character(1); path to a CSV file.

## Value

list with elements \`panel\` and \`loh_panel\` (character vectors).

## Examples

``` r
cfg <- tempfile(fileext = ".csv")
write.csv(data.frame(PANEL = c("TP53"), LOH_PANEL = c("TP53")), cfg, row.names = FALSE)
.load_panel_config(cfg)
#> $panel
#> [1] "TP53"
#> 
#> $loh_panel
#> [1] "TP53"
#> 
```
