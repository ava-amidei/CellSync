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
