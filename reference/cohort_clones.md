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
