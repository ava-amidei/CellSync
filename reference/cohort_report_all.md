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

  character(1); base results directory.

- out_dir:

  character(1); output report directory.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  additional arguments passed to the report functions. You may also
  supply \`oncoplot_fun\` (a function) and \`oncoplot_args\` (a list) to
  run a custom oncoplot step.

## Value

list with report outputs.
