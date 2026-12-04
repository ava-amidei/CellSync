# Cluster cells and assign labels

Perform clustering per sample and assign tumor/reference labels using
seeds.

## Usage

``` r
cluster_and_label(
  sce,
  feat,
  cfg,
  write_plots = TRUE,
  verbose = TRUE,
  umap_coords = NULL,
  cluster_ids = NULL
)
```

## Arguments

- sce:

  SingleCellExperiment; must contain VAF assay and required colData.

- feat:

  data.frame; output from \`build_features_and_seeds()\`.

- cfg:

  list; configuration list.

- write_plots:

  logical(1); write QC plots to \`cfg\$qc_plot_dir\`. The per-sample
  embedding panel is additionally gated by \`cfg\$qc_embedding_panel\`
  (default FALSE).

- verbose:

  logical(1); whether to emit progress messages.

- umap_coords:

  list or NULL; optional per-sample UMAP coordinates.

- cluster_ids:

  list or NULL; optional per-sample cluster IDs.

## Value

list with \`sce\`, \`per_cell\` data.frame, \`info\` data.frame, and
\`plot_paths\` (character vector of saved plots).

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
cfg <- default_cell_classification_config()
feat <- build_features_and_seeds(sce, cfg)
cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
table(cl$per_cell$final_label)
#> 
#>     tumor reference ambiguous 
#>       130        70         0 
```
