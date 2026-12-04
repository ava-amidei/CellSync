# Run all cohort reports

Convenience wrapper that runs the QC, CNV, genotype-protein, and clone
reports.

## Usage

``` r
cohort_report_all(
  results_dir = .default_results_dir(),
  out_dir = file.path(results_dir, "cohort_report"),
  overwrite = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- results_dir:

  character(1); base results directory, laid out as the \`cohort\_\*()\`
  steps write it: \`01_import/\`, \`02_qc/\`, \`02_cell_types/\`,
  \`03_cnv/\`, \`04_somatic/\`, \`05_clones/\`. Older layouts that used
  unnumbered folders (\`cell_types/\`, \`cnv/\`, \`somatic/\`,
  \`clones/\`) are still found when the numbered folder is absent.

- out_dir:

  character(1); output report directory.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional arguments passed to the report functions, including any of
  \`import_dir\`, \`qc_dir\`, \`celltypes_dir\`, \`cnv_dir\`,
  \`somatic_dir\`, or \`clones_dir\` to point a report at a different
  folder. You may also supply \`oncoplot_fun\` (a function) and
  \`oncoplot_args\` (a list) to run a custom oncoplot step.

## Value

list with report outputs.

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
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a15e7ac22/clones
#>   sample_id                                                   input_path
#> 1  TAP-0000 /tmp/RtmpBiRUzh/results_1c5a15e7ac22/03_cnv/TAP-0000.cnv.rds
#>                                                            output_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a15e7ac22/04_somatic/TAP-0000.somatic.rds
#>                                                                                       plot_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a15e7ac22/04_somatic/somatic_plots/somatic_enrichment_TAP-0000.png
#>   status error
#> 1  saved  <NA>
cohort_clones(somatic_dir = file.path(res_dir, "04_somatic"),
              out_dir = file.path(res_dir, "05_clones"), verbose = FALSE)
#>   sample_id
#> 1  TAP-0000
#>                                                             input_path
#> 1 /tmp/RtmpBiRUzh/results_1c5a15e7ac22/04_somatic/TAP-0000.somatic.rds
#>                                                          output_path status
#> 1 /tmp/RtmpBiRUzh/results_1c5a15e7ac22/05_clones/TAP-0000.clones.rds  saved
#>   error
#> 1  <NA>
rep <- cohort_report_all(results_dir = res_dir, verbose = FALSE)
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a15e7ac22/01_import
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a15e7ac22/02_qc
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a15e7ac22/02_cell_types
#> Warning: Protein metrics missing; skipping protein_hexbin.png.
names(rep)
#> [1] "qc"               "cnv"              "genotype_protein" "clones"          
#> [5] "oncoplot"        
```
