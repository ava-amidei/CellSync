# Rescue assignment for samples with missing silhouette score

Assign tumor/reference labels using the rescue Protein UMAP/clusters
from \`rescue_recluster_visualize()\`. This recalculates silhouette
metrics based on the rescue clusters.

## Usage

``` r
rescue_recluster_assign(
  clustered,
  rescue_vis,
  assignment_mode = c("automatic", "manual"),
  assignment_spec = NULL,
  cfg = NULL,
  write_plots = TRUE,
  out_dir = NULL,
  protein_assay = NULL,
  protein_normalization = NULL,
  marker_zscore = FALSE,
  cluster_id_map = NULL,
  save_panel = TRUE,
  panel_path = NULL,
  panel_width = NULL,
  panel_height = NULL,
  panel_dpi = 300,
  cluster_assay_label = NULL,
  vdj_sparsity_correction = NULL,
  vdj_sparsity_tumor_seed_frac_min = NULL,
  vdj_sparsity_non_seed_frac_min = NULL,
  vdj_sparsity_min_seed_total = NULL,
  vdj_sparsity_min_tumor_seed_n = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- clustered:

  list; output from \`cluster_and_label()\` or \`assign_cell_types()\`.

- rescue_vis:

  list; output from \`rescue_recluster_visualize()\`.

- assignment_mode:

  character(1); \`"manual"\` or \`"automatic"\`.

- assignment_spec:

  list or NULL; manual assignment specification.

- cfg:

  list or NULL; configuration overrides.

- write_plots:

  logical(1); whether to write QC plots.

- out_dir:

  character(1) or NULL; output directory.

- protein_assay:

  character(1) or NULL; protein assay override.

- protein_normalization:

  character(1) or NULL; \`"dsb"\` or \`"clr"\`.

- marker_zscore:

  logical(1); z-score marker expression.

- cluster_id_map:

  named vector/list or NULL; cluster ID remapping.

- save_panel:

  logical(1); save a combined panel plot.

- panel_path:

  character(1) or NULL; output panel path.

- panel_width:

  numeric(1) or NULL; panel width.

- panel_height:

  numeric(1) or NULL; panel height.

- panel_dpi:

  integer(1); panel DPI.

- cluster_assay_label:

  character(1) or NULL; subtitle for the cluster plot.

- vdj_sparsity_correction:

  logical(1) or NULL; override for VDJ sparsity correction during rescue
  assignment.

- vdj_sparsity_tumor_seed_frac_min:

  numeric(1) or NULL; override for minimum tumor-seed fraction used by
  VDJ sparsity correction.

- vdj_sparsity_non_seed_frac_min:

  numeric(1) or NULL; override for minimum non-seed fraction used by VDJ
  sparsity correction.

- vdj_sparsity_min_seed_total:

  integer(1) or NULL; override for minimum seeded cells required by VDJ
  sparsity correction.

- vdj_sparsity_min_tumor_seed_n:

  integer(1) or NULL; override for minimum tumor-seed count required by
  VDJ sparsity correction.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional configuration overrides.

## Value

list like \`assign_cell_types()\` plus \`silhouette_before\`,
\`silhouette_after\`, and \`rescued_samples\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
cfg <- default_cell_classification_config()
feat <- build_features_and_seeds(sce, cfg)
cl <- cluster_and_label(sce, feat, cfg, write_plots = FALSE, verbose = FALSE)
vis <- rescue_recluster_visualize(cl, cfg = cfg, min_cells = 50L,
                                  force_samples = "TAP-0000",
                                  save_panel = FALSE, verbose = FALSE)
res <- rescue_recluster_assign(cl, vis, cfg = cfg, write_plots = FALSE,
                               save_panel = FALSE, verbose = FALSE)
table(res$sce$cell_classification)
#> 
#>     tumor reference ambiguous 
#>       130        70         0 
```
