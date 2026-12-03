# Cohort CNV report

Summarize CNV burden and CNV similarity across samples.

## Usage

``` r
cohort_cnv_report(
  cnv_dir = file.path(.default_results_dir(), "03_cnv"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "02_cnv"),
  sample_order = NULL,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- cnv_dir:

  character(1); directory with CNV \`.rds\` files (as written by
  \`cohort_cnv()\`).

- out_dir:

  character(1); output directory.

- sample_order:

  character vector or NULL; if NULL, use CNV clustering order.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with tables, plots, and sample order.
