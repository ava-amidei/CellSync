# Run QC for a cohort of SCE files

Compute QC metrics, save plots, and optionally filter low-quality cells.

## Usage

``` r
cohort_qc(
  import_dir = file.path(.default_results_dir(), "01_import"),
  out_dir = file.path(.default_results_dir(), "02_qc"),
  plot_dir = file.path(out_dir, "qc_plots"),
  plot_mode = "summary",
  filter_low_quality = TRUE,
  DP_THRESH = NULL,
  GQ_THRESH = NULL,
  VAF_THRESH = NULL,
  AF_CUTOFF = NULL,
  vaf_threshold = NULL,
  cell_mutated_rate_hi_quantile = NULL,
  vaf_assay = NULL,
  dp_assay = NULL,
  gq_assay = NULL,
  ngt_assay = NULL,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list(),
  overwrite = FALSE,
  verbose = TRUE,
  qc_args = list(),
  qc_plot_args = list(),
  ...,
  make_plots = TRUE,
  gc_after_each = TRUE
)
```

## Arguments

- import_dir:

  character(1); directory with imported \`.rds\` files.

- out_dir:

  character(1); output directory for QC-filtered \`.rds\` files.

- plot_dir:

  character(1); output directory for QC plots (ignored if \`make_plots\`
  is FALSE).

- plot_mode:

  character(1); passed to \`qc_plot()\`.

- filter_low_quality:

  logical(1); whether to drop \`low_quality\` cells.

- DP_THRESH:

  numeric(1) or NULL; depth threshold passed to
  \`qc_compute()\`/\`qc_plot()\`.

- GQ_THRESH:

  numeric(1) or NULL; genotype quality threshold passed to
  \`qc_compute()\`/\`qc_plot()\`.

- VAF_THRESH:

  numeric(1) or NULL; callable VAF threshold passed to
  \`qc_compute()\`/\`qc_plot()\`.

- AF_CUTOFF:

  numeric(1) or NULL; deprecated and ignored.

- vaf_threshold:

  numeric(1) or NULL; alias for \`VAF_THRESH\` (if \`VAF_THRESH\` is
  NULL).

- cell_mutated_rate_hi_quantile:

  numeric(1) or NULL; passed to \`qc_compute()\`.

- vaf_assay:

  character vector or NULL; passed to \`qc_compute()\`.

- dp_assay:

  character vector or NULL; passed to \`qc_compute()\`.

- gq_assay:

  character vector or NULL; passed to \`qc_compute()\`.

- ngt_assay:

  character vector or NULL; passed to \`qc_compute()\`.

- write_report:

  logical(1); whether to run \`cohort_qc_report()\` after QC.

- report_dir:

  character(1) or NULL; output directory for the QC report.

- report_args:

  list; extra arguments passed to \`cohort_qc_report()\`.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- qc_args:

  list; extra arguments passed to \`qc_compute()\`.

- qc_plot_args:

  list; extra arguments passed to \`qc_plot()\`.

- ...:

  optional overrides forwarded to \`qc_compute()\` (unprefixed) and
  \`qc_plot()\` (use the \`qc_plot\_\` prefix for plot arguments).

- make_plots:

  logical(1); whether to generate QC plots (default TRUE).

- gc_after_each:

  logical(1); run garbage collection after each sample (default TRUE).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
base <- tempfile("cellsync_")
import_dir <- file.path(base, "01_import")
dir.create(import_dir, recursive = TRUE)
h5 <- system.file("extdata", "TAP-0000.h5", package = "CellSync")
saveRDS(create_sce_from_h5(h5_path = h5, verbose = FALSE),
        file.path(import_dir, "TAP-0000.sce.rds"))
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
res <- cohort_qc(import_dir = import_dir,
                 out_dir = file.path(base, "02_qc"), verbose = FALSE)
#> Computing QC metrics...
#> Detected VAF scale: 0-100; using VAF threshold 5 (assay units).
#> QC metrics complete.
#> Saving QC plots...
#> Generating QC plots...
#> QC plots complete.
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 755 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> QC plot files saved.
#> Warning: Directory not found: /tmp/RtmpxXv4ls/cellsync_1d2d48878f32/cell_types
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Protein metrics missing; skipping protein_hexbin.png.
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
