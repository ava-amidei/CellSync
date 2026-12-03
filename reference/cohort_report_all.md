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
