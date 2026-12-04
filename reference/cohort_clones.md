# Run clone inference for a cohort

Run \`infer_clones()\` for each sample and save the full result list.

## Usage

``` r
cohort_clones(
  somatic_dir = file.path(.default_results_dir(), "04_somatic"),
  out_dir = file.path(.default_results_dir(), "05_clones"),
  overwrite = FALSE,
  verbose = TRUE,
  clone_args = list(),
  sample_ids = NULL,
  ...,
  write_report = TRUE,
  report_dir = NULL,
  report_args = list(),
  cn_subclones = TRUE,
  cn_subclone_args = list()
)
```

## Arguments

- somatic_dir:

  character(1); directory with somatic \`.rds\` files (from
  \`cohort_somatic()\`), or SCE \`.rds\` files.

- out_dir:

  character(1); output directory for clone \`.rds\` files and clone
  output files.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- clone_args:

  list; extra arguments passed to \`infer_clones()\`.

- sample_ids:

  character vector or NULL; optional sample IDs to process.

- ...:

  optional overrides forwarded to \`infer_clones()\`. You can prefix
  arguments with \`clone\_\` to avoid name collisions, or \`report\_\`
  to target the report step.

- write_report:

  logical(1); whether to run \`cohort_clone_report()\` after cloning.

- report_dir:

  character(1) or NULL; output directory for the clone report.

- report_args:

  list; extra arguments passed to \`cohort_clone_report()\`.

- cn_subclones:

  logical(1); whether to split SNV clones by subclonal copy-number
  losses/LOH with \`add_cn_subclones()\` after \`infer_clones()\`
  (default TRUE). The saved result then holds the final clones in
  \`clone_info\$cell2clone\`, the SNV clones in
  \`clone_info\$cell2clone_snv\`, and the CN evidence in
  \`clone_info\$cn_subclones\`.

- cn_subclone_args:

  list; extra arguments passed to \`add_cn_subclones()\` (and from there
  to \`infer_cn_subclones()\`), e.g. \`h5_path\` or thresholds.

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.

## Examples

``` r
res_dir <- tempfile("results_")
dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
cohort_somatic(cnv_dir = file.path(res_dir, "03_cnv"),
               out_dir = file.path(res_dir, "04_somatic"), verbose = FALSE)
#> Classifying variants and collecting metrics...
#> Warning: protein_coding_only=TRUE but no functional annotation columns found; skipping protein-coding filter.
#> Warning: exclude_synonymous=TRUE but no exonic annotation column found; skipping synonymous filter.
#> annotation_action='label': keeping 0 annotation-failing variants alongside 1000 passing (nothing removed).
#> Optional per-variant background-error filter disabled.
#> Variant classification complete.
#> Warning: Removed 15 rows containing missing values or values outside the scale range
#> (`geom_ribbon()`).
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a5b94305c/clones
#>   sample_id                                                   input_path
#> 1  TAP-0000 /tmp/RtmpBiRUzh/results_1c5a5b94305c/03_cnv/TAP-0000.cnv.rds
#>                                                            output_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a5b94305c/04_somatic/TAP-0000.somatic.rds
#>                                                                                       plot_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a5b94305c/04_somatic/somatic_plots/somatic_enrichment_TAP-0000.png
#>   status error
#> 1  saved  <NA>
res <- cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
                     out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
res[, c("sample_id", "status")]
#>   sample_id status
#> 1  TAP-0000  saved
```
