# Run all cohort reports (legacy name)

Legacy wrapper for \`cohort_report_all()\`.

## Usage

``` r
cohort_cohort_report_all(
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

list with report outputs (see
[`cohort_report_all()`](https://ava-amidei.github.io/CellSync/reference/cohort_report_all.md)).

## Examples

``` r
res_dir <- tempfile("results_")
dir.create(file.path(res_dir, "03_cnv"), recursive = TRUE, showWarnings = FALSE)
invisible(file.copy(system.file("extdata", "TAP-0000.sce.rds", package = "CellSync"),
          file.path(res_dir, "03_cnv", "TAP-0000.cnv.rds")))
rep <- cohort_cohort_report_all(results_dir = res_dir, verbose = FALSE)
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a72de22dc/01_import
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a72de22dc/02_qc
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a72de22dc/02_cell_types
#> Warning: Protein metrics missing; skipping protein_hexbin.png.
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a72de22dc/04_somatic
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a72de22dc/05_clones
#> Warning: Directory not found: /tmp/RtmpBiRUzh/results_1c5a72de22dc/05_clones
#> Warning: clone_id missing or empty across samples; clone plots will be skipped.
names(rep)
#> [1] "qc"               "cnv"              "genotype_protein" "clones"          
#> [5] "oncoplot"        
```
