# Cohort QC report

Summarize QC metrics, protein metrics, and tumor/reference composition
for a cohort.

## Usage

``` r
cohort_qc_report(
  import_dir = file.path(.default_results_dir(), "01_import"),
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  celltypes_dir = file.path(.default_results_dir(), "02_cell_types"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "01_qc"),
  plot_dir = file.path(out_dir, "qc"),
  sample_order = NULL,
  isotype_marker = "mmIgG",
  background_k = 5L,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- import_dir:

  character(1); directory with raw SCE \`.rds\` files.

- qc_dir:

  character(1); directory with QC-filtered SCE \`.rds\` files.

- celltypes_dir:

  character(1); directory with cell type SCE \`.rds\` files (as written
  by \`cohort_assign_cell_types()\`).

- out_dir:

  character(1); output directory.

- plot_dir:

  character(1) or NULL; directory for plots.

- sample_order:

  character vector or NULL; if NULL, load from \`sample_order.tsv\` in
  \`out_dir\`.

- isotype_marker:

  character(1); marker name to use for protein background.

- background_k:

  integer(1); bottom-k size for background fallback.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with output paths and summary table.
