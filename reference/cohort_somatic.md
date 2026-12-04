# Run somatic classification for a cohort

Classify somatic variants for each sample and save the full result list.

## Usage

``` r
cohort_somatic(
  cnv_dir = file.path(.default_results_dir(), "03_cnv"),
  out_dir = file.path(.default_results_dir(), "04_somatic"),
  plot_dir = file.path(out_dir, "somatic_plots"),
  overwrite = FALSE,
  verbose = TRUE,
  make_plots = TRUE,
  plot_width = 12,
  plot_height = 8,
  plot_dpi = 300,
  somatic_args = list(),
  plot_args = list(),
  sample_ids = NULL,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list(),
  ...,
  gc_after_each = TRUE
)
```

## Arguments

- cnv_dir:

  character(1); directory with CNV \`.rds\` files.

- out_dir:

  character(1); output directory for somatic \`.rds\` files.

- plot_dir:

  character(1); output directory for somatic enrichment plots.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- make_plots:

  logical(1); whether to generate enrichment plots.

- plot_width:

  numeric(1); plot width in inches.

- plot_height:

  numeric(1); plot height in inches.

- plot_dpi:

  integer(1); plot DPI.

- somatic_args:

  list; extra arguments passed to \`classify_variants_and_collect()\`.

- plot_args:

  list; extra arguments passed to \`make_variant_enrichment_plot()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- write_report:

  logical(1); whether to run \`cohort_genotype_protein_report()\` after
  somatic calling.

- report_dir:

  character(1) or NULL; output directory for the genotype-protein
  report.

- report_args:

  list; extra arguments passed to \`cohort_genotype_protein_report()\`.

- ...:

  optional overrides forwarded to somatic calling/plotting. Unprefixed
  arguments are applied to \`somatic_args\`; use \`plot\_\` to target
  plot arguments and \`report\_\` to target report arguments.

- gc_after_each:

  logical(1); run garbage collection after each sample (default TRUE).

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`plot_path\`, \`status\`, and \`error\`.

## Examples

``` r
base <- tempfile("cellsync_")
cnv_dir <- file.path(base, "03_cnv")
dir.create(cnv_dir, recursive = TRUE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(cnv_dir, "TAP-0000.cnv.rds")))
res <- cohort_somatic(cnv_dir = cnv_dir,
                      out_dir = file.path(base, "04_somatic"),
                      verbose = FALSE)
#> Classifying variants and collecting metrics...
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> annotation_action='label': keeping 0 annotation-failing variants alongside 1000 passing (nothing removed).
#> Optional per-variant background-error filter disabled.
#> Variant classification complete.
#> Warning: Removed 15 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).
#> Warning: Directory not found: /tmp/RtmpBiRUzh/cellsync_1c5a37a5a6ed/clones
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
