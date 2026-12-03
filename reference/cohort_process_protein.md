# Run protein processing for a cohort

Run \`process_protein()\` for each sample and save the updated SCE.

## Usage

``` r
cohort_process_protein(
  qc_dir = file.path(.default_results_dir(), "02_qc"),
  out_dir = file.path(.default_results_dir(), "02_protein"),
  overwrite = FALSE,
  verbose = TRUE,
  protein_args = list(),
  ...
)
```

## Arguments

- qc_dir:

  character(1); directory with QC \`.rds\` files.

- out_dir:

  character(1); output directory for protein-processed \`.rds\` files.

- overwrite:

  logical(1); whether to overwrite existing outputs.

- verbose:

  logical(1); whether to emit progress messages.

- protein_args:

  list; extra arguments passed to \`process_protein()\`.

- ...:

  optional overrides forwarded to \`process_protein()\`. You can also
  prefix arguments with \`protein\_\` to avoid name collisions.

## Value

data.frame with columns \`sample_id\`, \`input_path\`, \`output_path\`,
\`status\`, and \`error\`.
