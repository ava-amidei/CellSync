# Plot protein UMAP panels

Compute a UMAP embedding from protein features and save a faceted plot.

## Usage

``` r
plot_protein_umap_panel(
  sce,
  altExp_name = "Protein",
  assay_candidates = c("dsb", "logcounts", "counts", "Protein"),
  markers = NULL,
  seed = 123,
  n_neighbors = 30,
  min_dist = 0.25,
  metric = "cosine",
  scale_features = TRUE,
  max_cells = 50000,
  point_size = 0.2,
  point_alpha = 0.85,
  facet_ncol = 4,
  out_png = "protein_umap_facets.png",
  out_dir = NULL,
  expression_scale = c("raw", "zscore"),
  cap_expression = TRUE,
  width = 16,
  height = 11,
  dpi = 300,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain Protein altExp with assays.

- altExp_name:

  character(1); Protein altExp name.

- assay_candidates:

  character vector; candidate assay names to plot.

- markers:

  character vector or NULL; markers to plot (default all).

- seed:

  integer(1); random seed for UMAP.

- n_neighbors:

  integer(1); UMAP neighbors.

- min_dist:

  numeric(1); UMAP min_dist.

- metric:

  character(1); distance metric for UMAP.

- scale_features:

  logical(1); z-score markers before UMAP.

- max_cells:

  integer(1); downsample to this many cells.

- point_size:

  numeric(1); point size for plots.

- point_alpha:

  numeric(1); point alpha for plots.

- facet_ncol:

  integer(1); number of facet columns.

- out_png:

  character(1); output PNG filename.

- out_dir:

  character(1) or NULL; output directory.

- expression_scale:

  character(1); \`"raw"\` or \`"zscore"\` for coloring.

- cap_expression:

  logical(1); cap expression at 1st/99th percentiles.

- width:

  numeric(1); plot width in inches.

- height:

  numeric(1); plot height in inches.

- dpi:

  integer(1); plot DPI.

- verbose:

  logical(1); whether to emit progress messages.

## Value

Invisible list with \`plot\`, \`umap\`, \`assay_used\`, \`markers\`,
\`cells_used\`.

## Details

Writes a PNG file to \`out_png\` (optionally under \`out_dir\`).

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
p <- plot_protein_umap_panel(sce, markers = c("CD138(Syndecan-1)", "CD3", "CD19"))
#> Computing UMAP (n_neighbors=30, min_dist=0.25) ...
#> Saved protein UMAP panel: protein_umap_facets.png
class(p)
#> [1] "list"
```
