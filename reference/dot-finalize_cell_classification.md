# Finalize cell classification labels

Add labels to colData and generate optional QC plots.

## Usage

``` r
.finalize_cell_classification(
  sce,
  feat,
  per_cell,
  cl_info = NULL,
  cl_plot_paths = NULL,
  umap_df = NULL,
  cfg,
  write_plots = TRUE,
  verbose = TRUE
)
```

## Arguments

- sce:

  SingleCellExperiment; object to update.

- feat:

  data.frame; output from \`build_features_and_seeds()\`.

- per_cell:

  data.frame; output from \`cluster_and_label()\`.

- cl_info:

  data.frame or NULL; cluster diagnostics.

- cl_plot_paths:

  character vector or NULL; paths to cluster plots.

- umap_df:

  data.frame or NULL; exact UMAP coordinates used for cell
  classification with columns \`cell\`, \`UMAP1\`, and \`UMAP2\`.

- cfg:

  list; configuration list.

- write_plots:

  logical(1); whether to write QC plots.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with \`sce\`, \`per_cell\`, \`cluster_log\`, \`cluster_plots\`,
\`biology_qc_plot\`, and \`config\`.

## Examples

``` r
if (FALSE) { # \dontrun{
res <- .finalize_cell_classification(sce, feat, per_cell, cfg = cfg)
} # }
```
