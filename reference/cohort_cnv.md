# Run CNV for a cohort of QC-filtered SCE files

Calculate single-cell CNV profiles for each sample.

## Usage

``` r
cohort_cnv(
  qc_dir = file.path(.default_results_dir(), "02_cell_types"),
  out_dir = file.path(.default_results_dir(), "03_cnv"),
  plot_dir = file.path(out_dir, "segmented_profiles"),
  overwrite = FALSE,
  verbose = TRUE,
  make_plots = TRUE,
  plot_args = list(),
  cnv_args = list(),
  sample_ids = NULL,
  ...,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list()
)
```

## Arguments

- qc_dir:

  character(1); directory with per-sample \`.rds\` files that carry a
  \`cell_classification\` column (the reference cells are the
  copy-number baseline). Defaults to the output of
  \`cohort_assign_cell_types()\`.

- out_dir:

  character(1); output directory for CNV \`.rds\` files.

- plot_dir:

  character(1); output directory for CNV plots.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- make_plots:

  logical(1); whether to generate CNV plots.

- plot_args:

  list; extra arguments passed to \`plot_sc_segmented_cnv_profile()\`.

- cnv_args:

  list; extra arguments passed to
  \`calculate_SC_CN_PaperMethod_Centered()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides forwarded to CNV computation/plotting. Unprefixed
  arguments are applied to \`cnv_args\`; use \`plot\_\` to target plot
  arguments and \`report\_\` to target report arguments.

- write_report:

  logical(1); whether to run \`cohort_cnv_report()\` after CNV.

- report_dir:

  character(1) or NULL; output directory for the CNV report.

- report_args:

  list; extra arguments passed to \`cohort_cnv_report()\`.

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`plot_path\`, \`status\`, and \`error\`.

## Examples

``` r
# \donttest{
base <- tempfile("cellsync_")
ct_dir <- file.path(base, "02_cell_types")
dir.create(ct_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(ct_dir, "TAP-0000.celltypes.rds")))
res <- cohort_cnv(qc_dir = ct_dir, out_dir = file.path(base, "03_cnv"),
                  verbose = FALSE)
#> GC column 'gc_content' missing; computing GC content.
#> Calculating GC content for altExp 'CNV'...
#> Assigned GC for 200/200 bins (may include NAs where sequence invalid).
#> Starting CNV calculation (Centered=TRUE) for 1 samples...
#> 
#> Processing sample: TAP-0000
#> GC correction is running
#> It may significantly increase analysis time; disable with perform_gc_correction = FALSE.
#> 
#> Combining results into main SCE object...
#> 
#> Final assays in altExp 'CNV': read_counts, doubly_normalized, relative_ploidy, copy_number, log2ratio
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
# }
```
