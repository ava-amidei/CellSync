# Cohort genotype-protein association report

Compute variant/clone associations with protein markers across a cohort.

## Usage

``` r
cohort_genotype_protein_report(
  somatic_dir = file.path(.default_results_dir(), "04_somatic"),
  clones_dir = NULL,
  out_dir = file.path(.default_results_dir(), "cohort_report", "03_geno_protein"),
  protein_assay = "dsb",
  event_mode = NULL,
  top_n_per_sample = 10L,
  top_k_events = 20L,
  n_min_per_group = 10L,
  sample_order = NULL,
  overwrite = FALSE,
  verbose = TRUE
)
```

## Arguments

- somatic_dir:

  character(1); directory with somatic \`.rds\` files (list with \`sce\`
  and \`plot.df\`, as written by \`cohort_somatic()\`).

- clones_dir:

  character(1) or NULL; directory with clone \`.rds\` files.

- out_dir:

  character(1); output directory.

- protein_assay:

  character(1); protein assay to use (default "dsb").

- event_mode:

  character(1); "variant", "clone", or "both".

- top_n_per_sample:

  integer(1); top variants per sample to seed events.

- top_k_events:

  integer(1); max events to keep across cohort.

- n_min_per_group:

  integer(1); minimum cells per group.

- sample_order:

  character vector or NULL; if NULL, load from \`sample_order.tsv\` in
  \`out_dir\`.

- overwrite:

  logical(1); whether to overwrite outputs.

- verbose:

  logical(1); whether to emit progress messages.

## Value

list with association table and plot paths.
