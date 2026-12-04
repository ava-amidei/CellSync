# Run cell type visualization for a cohort

Run \`visualize_cell_types()\` for each sample and save the
visualization output.

## Usage

``` r
cohort_visualize_cell_types(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_cell_types_visualization"),
  plot_dir = file.path(out_dir, "cell_classification"),
  overwrite = FALSE,
  verbose = TRUE,
  vis_args = list(),
  sample_ids = NULL,
  ...,
  vdj_chain = NULL,
  summary_path = NULL
)
```

## Arguments

- qc_dir:

  character(1); directory with QC \`.rds\` files.

- out_dir:

  character(1); output directory for visualization \`.rds\` files.

- plot_dir:

  character(1); base directory for visualization outputs.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- vis_args:

  list; extra arguments passed to \`visualize_cell_types()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides forwarded to \`visualize_cell_types()\`. You can
  prefix arguments with \`vis\_\` or \`cell_type\_\` to avoid name
  collisions.

- vdj_chain:

  character(1) or NULL; VDJ chain mode for clonotype-based
  seeding/plots: \`"full"\`, \`"heavy"\`, or \`"light"\`.

- summary_path:

  character(1) or NULL; output CSV path for the cohort summary (set to
  NULL to skip writing).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
base <- tempfile("cellsync_")
qc_dir <- file.path(base, "02_qc")
dir.create(qc_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(qc_dir, "TAP-0000.qc.rds")))
res <- cohort_visualize_cell_types(
    qc_dir = qc_dir,
    out_dir = file.path(base, "02_cell_types_visualization"),
    verbose = FALSE)
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
