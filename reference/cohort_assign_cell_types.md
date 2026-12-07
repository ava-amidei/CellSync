# Run cell type assignment for a cohort

Run \`assign_cell_types()\` for each sample using saved visualization
outputs.

## Usage

``` r
cohort_assign_cell_types(
  vis_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  out_dir = file.path(.default_results_dir(), "02_cell_types"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  assign_args = list(),
  sample_ids = NULL,
  ...,
  vdj_chain = NULL,
  summary_path = file.path(out_dir, "cohort_assign_cell_types_summary.csv")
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

- assign_args:

  list; extra arguments passed to \`assign_cell_types()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides forwarded to \`assign_cell_types()\`. You can
  prefix arguments with \`assign\_\` to avoid name collisions.

- vdj_chain:

  character(1) or NULL; VDJ chain mode for clonotype-based
  seeding/plots: \`"full"\`, \`"heavy"\`, or \`"light"\`.

- summary_path:

  character(1) or NULL; output CSV path for the cohort summary (set to
  NULL to skip writing).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, \`error\`, and silhouette metrics.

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
#> 1  TAP-0000 /tmp/RtmpyziXYl/cellsync_1c6b79c17284/02_qc/TAP-0000.qc.rds
#>                                                                                    output_path
#> 1 /tmp/RtmpyziXYl/cellsync_1c6b79c17284/02_cell_types_visualization/TAP-0000.celltypes_vis.rds
#>   status error
#> 1  saved  <NA>
res <- cohort_assign_cell_types(vis_dir = vis_dir,
                                out_dir = file.path(base, "02_cell_types"),
                                verbose = FALSE)
#> Manual rescue assignment requires assignment_spec; falling back to automatic.
#>   [reference arm] TAP-0000                     ok                       tumour   130 / reference    70
#> Warning: No finite marker expression values found for Biology QC plot; skipping marker panel.
#> Silhouette (tumor/reference) for TAP-0000: 0.87
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
# }
```
