# Assign cell types using manual or automatic mode

Apply cluster-level labels using manual assignment or automatic logic.

## Usage

``` r
assign_cell_types(
  sce,
  umap_coords,
  clusters,
  assignment_mode = c("manual", "automatic"),
  assignment_spec = NULL,
  cfg = NULL,
  write_plots = TRUE,
  out_dir = NULL,
  protein_assay = NULL,
  protein_normalization = NULL,
  cluster_assay = NULL,
  seed_variants = NULL,
  cell_type_markers = NULL,
  tumor_marker_classes = NULL,
  reference_marker_classes = NULL,
  marker_zscore = FALSE,
  umap_point_size = NULL,
  cluster_id_map = NULL,
  save_panel = TRUE,
  panel_path = NULL,
  panel_width = NULL,
  panel_height = NULL,
  panel_dpi = 300,
  cluster_assay_label = NULL,
  vdj_chain = NULL,
  verbose = TRUE,
  ...
)
```

## Arguments

- sce:

  SingleCellExperiment; object to label.

- umap_coords:

  matrix/data.frame or list; precomputed UMAP coordinates.

- clusters:

  vector/data.frame or list; precomputed cluster IDs.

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

- cluster_assay:

  character(1) or NULL; assay used to derive the supplied
  embedding/clusters: \`"vaf"\` or \`"protein"\`.

- seed_variants:

  character vector or NULL; optional variant or gene names used when
  \`cfg\$seed_method = "variant"\`. Cells with NGT \`1\` or \`2\` for
  any matched query are tumor seeds; cells with NGT \`0\` for all
  matched queries are reference seeds.

- cell_type_markers:

  named list or NULL; optional marker definitions for per-cell
  marker-based typing. Each entry name becomes an output label and each
  entry should define \`positive\` and optional \`negative\` markers.
  When \`cfg\$seed_method = "protein"\` and marker-class mappings are
  supplied below, these marker classes are also used for protein
  seeding.

- tumor_marker_classes:

  character vector or NULL; optional marker-based cluster classes that
  should be converted to \`final_label = "tumor"\`. With
  \`cfg\$seed_method = "protein"\`, these classes also define tumor
  seeds from the per-cell marker calls.

- reference_marker_classes:

  character vector or NULL; optional marker-based cluster classes that
  should be converted to \`final_label = "reference"\`. With
  \`cfg\$seed_method = "protein"\`, these classes also define reference
  seeds from the per-cell marker calls.

- marker_zscore:

  logical(1); z-score marker expression.

- umap_point_size:

  numeric(1) or NULL; point size for UMAP plots.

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

  character(1) or NULL; optional subtitle for the cluster plot (e.g.,
  "VAF assay clustering").

- vdj_chain:

  character(1) or NULL; VDJ chain mode for clonotype-based
  seeding/plots: \`"full"\`, \`"heavy"\`, or \`"light"\`.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional configuration overrides.

## Value

list with \`sce\`, \`per_cell\`, \`cluster_log\`, \`cluster_plots\`,
\`biology_qc_plot\`, and \`config\`.

## Examples

``` r
sce <- readRDS(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"))
vis <- visualize_cell_types(sce, write_plots = FALSE, verbose = FALSE)
res <- assign_cell_types(sce, vis$umap, vis$clusters,
                         assignment_mode = "automatic", write_plots = FALSE,
                         save_panel = FALSE, verbose = FALSE)
table(res$sce$cell_classification)
#> 
#>     tumor reference ambiguous 
#>       130        70         0 
```
