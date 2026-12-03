# Cohort clone feature table

Build clone feature tables for every \`.clones.rds\` file in a cohort
directory. Writes one CSV per sample and a combined CSV across all
samples.

## Usage

``` r
cohort_clone_feature_table(
  clones_dir = file.path(.default_results_dir(), "05_clones"),
  out_dir = file.path(clones_dir, "clone_tables"),
  combined_name = "clone_features_all_samples.csv",
  overwrite = FALSE,
  verbose = TRUE,
  ...
)
```

## Arguments

- clones_dir:

  character(1); directory containing \`.clones.rds\` files.

- out_dir:

  character(1); output directory for clone feature CSVs.

- combined_name:

  character(1); filename for the combined CSV.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- ...:

  forwarded to \`clone_feature_table()\`.

## Value

list with \`per_sample_paths\`, \`combined_path\`, and
\`combined_table\`.
