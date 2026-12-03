# Cohort clone composition report

Summarize clone composition and diversity across samples.

## Usage

``` r
cohort_clone_report(
  clones_dir = file.path(.default_results_dir(), "05_clones"),
  out_dir = file.path(.default_results_dir(), "cohort_report", "04_clones"),
  sample_order = NULL,
  min_clone_frac = 0.01,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- clones_dir:

  character(1); directory with clone \`.rds\` files (as written by
  \`cohort_clones()\`).

- out_dir:

  character(1); output directory.

- sample_order:

  character vector or NULL; if NULL, load from \`sample_order.tsv\` in
  \`out_dir\`.

- min_clone_frac:

  numeric(1); mean fraction cutoff for collapsing clones into "Other".

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with tables and plots.
