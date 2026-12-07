# Run rescue reclustering for a cohort

Run \`assign_cell_types()\` and rescue reclustering steps for each
sample using saved visualization outputs.

## Usage

``` r
cohort_rescue_recluster(
  vis_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  out_dir = file.path(.default_results_dir(), "02_cell_types"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  vis_args = list(),
  assign_args = list(),
  rescue_args = list(),
  sample_ids = NULL,
  ...,
  summary_path = file.path(out_dir, "cohort_rescue_recluster_summary.csv")
)
```

## Arguments

- vis_dir:

  character(1); directory with visualization \`.rds\` files.

- out_dir:

  character(1); output directory for assigned \`.rds\` files.

- plot_dir:

  character(1); base directory for assignment outputs.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- vis_args:

  list; extra arguments passed to \`visualize_cell_types()\` when
  recomputing UMAPs/clusters (non-empty triggers recomputation).

- assign_args:

  list; extra arguments passed to \`assign_cell_types()\`.

- rescue_args:

  list; extra arguments passed to \`rescue_recluster_visualize()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides for the rescue workflow. Unprefixed arguments are
  applied to \`rescue_args\` by default. Use \`vis\_\`, \`assign\_\`, or
  \`rescue\_\` prefixes to target a specific step.

- summary_path:

  character(1) or NULL; output CSV path for the cohort summary (set to
  NULL to skip writing).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, \`error\`, \`final_panel_assay\`, rescue flag, and
silhouette metrics.

## Examples

``` r
# \donttest{
base <- tempfile("cellsync_")
qc_dir <- file.path(base, "02_qc")
vis_dir <- file.path(base, "02_cell_types_visualization")
dir.create(qc_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(qc_dir, "TAP-0000.qc.rds")))
cohort_visualize_cell_types(qc_dir = qc_dir, out_dir = vis_dir, verbose = FALSE)
#>   sample_id                                                  input_path
#> 1  TAP-0000 /tmp/RtmpyziXYl/cellsync_1c6b7cafcea2/02_qc/TAP-0000.qc.rds
#>                                                                                    output_path
#> 1 /tmp/RtmpyziXYl/cellsync_1c6b7cafcea2/02_cell_types_visualization/TAP-0000.celltypes_vis.rds
#>   status error
#> 1  saved  <NA>
## force_samples re-clusters a sample even when it would not be flagged.
res <- cohort_rescue_recluster(vis_dir = vis_dir,
                               out_dir = file.path(base, "02_cell_types"),
                               rescue_args = list(force_samples = "TAP-0000",
                                                  min_cells = 50L),
                               verbose = FALSE)
#> Manual rescue assignment requires assignment_spec; falling back to automatic.
#>   [reference arm] TAP-0000                     ok                       tumour   130 / reference    70
#> Warning: No finite marker expression values found for Biology QC plot; skipping marker panel.
#> Silhouette (tumor/reference) for TAP-0000 (pre-rescue (vaf)): 0.87
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
# }
```
