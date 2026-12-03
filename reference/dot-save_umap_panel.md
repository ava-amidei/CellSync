# Save UMAP panel plot

Save UMAP panel plot

## Usage

``` r
.save_umap_panel(
  plots,
  cfg,
  path,
  include_final = FALSE,
  panel_annotation = NULL,
  width = NULL,
  height = NULL,
  dpi = 300
)
```

## Arguments

- plots:

  list; ggplot objects from \`.make_umap_plots()\`.

- cfg:

  list; configuration list (for default sizes).

- path:

  character(1); output file path.

- include_final:

  logical(1); include final label panel if present.

- panel_annotation:

  character(1) or NULL; optional annotation for the panel.

- width:

  numeric(1) or NULL; width in inches.

- height:

  numeric(1) or NULL; height in inches.

- dpi:

  integer(1); plot DPI.

## Value

character(1) path to the saved panel.

## Examples

``` r
if (FALSE) { # \dontrun{
.save_umap_panel(plots, cfg, path = "umap_panel.png")
} # }
```
